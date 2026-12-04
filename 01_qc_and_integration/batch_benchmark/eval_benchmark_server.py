# ============================================================
# 合并评估脚本 v2: scib_metrics Benchmarker 逐方法评估 + 增量保存 + 断点续跑
# - 7 方法: Uncorrected/Harmony/BBKNN/scVI/scANVI/RPCA/FastMNN
# - 每个方法独立 Benchmarker, 完成后立即保存到 partial CSV
# - 重跑自动跳过已完成方法 (超时续跑友好)
# - 全部完成后合并 + 输出仿 benchmarker 热图
# 环境变量: BATCH_KEY (Datasers_type/orig.ident), NJOBS (建议设为 1 或 2)
# ============================================================
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '2')
os.environ.setdefault('OMP_NUM_THREADS', '2')
os.environ.setdefault('MKL_NUM_THREADS', '2')
import scanpy as sc
import anndata
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os, sys, time, warnings, gc
warnings.filterwarnings('ignore')

BASE = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"
os.chdir(BASE)

BATCH_KEY = os.environ.get('BATCH_KEY', 'Datasers_type')
LABEL_KEY = 'celltype_L2'
# 读取并行数，但强制限制在 1~2 之间，避免线程冲突
N_JOBS = int(os.environ.get('NJOBS', '2'))
if N_JOBS > 2:
    print(f"Warning: NJOBS={N_JOBS} exceeds thread limit, resetting to 2")
    N_JOBS = 2
elif N_JOBS < 1:
    N_JOBS = 1

METHODS = {
    'Uncorrected': None,
    'Harmony':   {'h5ad': 'Harmony'},
    'BBKNN':     {'h5ad': 'BBKNN'},
    'scVI':      {'h5ad': 'scVI'},
    'scANVI':    {'h5ad': 'scANVI'},
    'RPCA':      {'csv': 'SeuratRPCA'},
    'FastMNN':   {'csv': 'FastMNN'},
}

PARTIAL = f"{BASE}/results/benchmark_partial_{BATCH_KEY}.csv"
FINAL   = f"{BASE}/results/benchmark_summary_{BATCH_KEY}.csv"

print("=" * 70)
print("scib_metrics Benchmarker 逐方法评估 v2")
print("=" * 70)
print(f"时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
print(f"batch_key = {BATCH_KEY}, n_jobs = {N_JOBS}")

# ---------- 1. 加载基础数据 + 预处理 ----------
print("\n[1/5] 加载 merged_filtered.h5ad ...")
t0 = time.time()
adata = sc.read_h5ad(f"{BASE}/data/merged_filtered.h5ad")
print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes, {time.time()-t0:.0f}s")

print("  预处理 (normalize+log1p+HVG4000+scale+PCA50)...")
t0 = time.time()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=4000, flavor='seurat_v3',
                             batch_key='orig.ident')
adata = adata[:, adata.var['highly_variable']].copy()
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=50, svd_solver='arpack')
adata.obsm['Uncorrected'] = adata.obsm['X_pca'].copy()
print(f"  预处理完成 {time.time()-t0:.0f}s")

# ---------- 2. 加载各方法 embedding ----------
print("\n[2/5] 加载各方法 embedding ...")
loaded = ['Uncorrected']
emb_index_sets = {}

for name, src in METHODS.items():
    if name == 'Uncorrected':
        continue
    emb = None
    if src and 'h5ad' in src:
        hpath = f"{BASE}/results/{src['h5ad']}_raw.h5ad"
        if os.path.exists(hpath):
            t0 = time.time()
            print(f"  [{name}] 从 h5ad 读取 ...")
            m = sc.read_h5ad(hpath)
            key = 'X_emb' if 'X_emb' in m.obsm else 'X_pca'
            emb = m.obsm[key]
            idx = m.obs_names
            del m; gc.collect()
            print(f"    shape={emb.shape}, key={key}, {time.time()-t0:.0f}s")
    if emb is None and src and 'csv' in src:
        cpath = f"{BASE}/results/{src['csv']}_emb.csv"
        if os.path.exists(cpath):
            t0 = time.time()
            print(f"  [{name}] 从 CSV 读取 ...")
            df = pd.read_csv(cpath, index_col=0)
            emb = df.values.astype(np.float32)
            idx = pd.Index(df.index)
            print(f"    shape={emb.shape}, {time.time()-t0:.0f}s")
    if emb is None:
        print(f"  [{name}] 结果未找到, 跳过")
        continue
    emb_index_sets[name] = set(idx)
    adata.obsm[name] = emb
    loaded.append(name)

print(f"  已加载方法: {loaded}")

# 对齐公共细胞
print("  对齐公共细胞 ...")
common = adata.obs_names
for name, s in emb_index_sets.items():
    common = common[common.isin(s)]
print(f"  公共细胞: {adata.n_obs:,} -> {len(common):,}")
if len(common) < adata.n_obs:
    adata = adata[list(common)].copy()
    for name in list(adata.obsm.keys()):
        if name not in emb_index_sets and name != 'Uncorrected':
            continue
        if name in emb_index_sets:
            src = METHODS[name]
            if src and 'csv' in src:
                df = pd.read_csv(f"{BASE}/results/{src['csv']}_emb.csv", index_col=0)
                adata.obsm[name] = df.loc[list(common)].values.astype(np.float32)
            elif src:
                m = sc.read_h5ad(f"{BASE}/results/{src['h5ad']}_raw.h5ad")
                key = 'X_emb' if 'X_emb' in m.obsm else 'X_pca'
                adata.obsm[name] = m[list(common)].obsm[key]
                del m; gc.collect()
print(f"  最终评估细胞数: {adata.n_obs:,}")

# ---------- 3. obs 列 ----------
print("\n[3/5] 构造 obs 列 ...")
batch_col = adata.obs[BATCH_KEY]
if isinstance(batch_col.dtype, pd.CategoricalDtype):
    adata.obs['batch'] = batch_col.cat.add_categories('NA').fillna('NA').astype(str)
else:
    adata.obs['batch'] = batch_col.fillna('NA').astype(str)
adata.obs['cell_type'] = adata.obs[LABEL_KEY].astype(str)
print(f"  batch 类别数: {adata.obs['batch'].nunique()}")
print(f"  cell_type 类别数: {adata.obs['cell_type'].nunique()}")

# ---------- 4. 逐方法评估 + 增量保存 ----------
print("\n[4/5] 逐方法 Benchmarker 评估 ...")
from scib_metrics.benchmark import Benchmarker

done = set()
if os.path.exists(PARTIAL):
    try:
        d0 = pd.read_csv(PARTIAL)
        if 'method' in d0.columns:
            done = set(d0['method'])
            print(f"  已检测到 {len(done)} 个已完成方法: {sorted(done)}")
    except Exception as e:
        print(f"  读取 partial 失败: {e}, 重新开始")

for name in loaded:
    if name in done:
        print(f"  [{name}] 已完成, 跳过")
        continue
    print(f"\n  === 评估 {name} (开始 {time.strftime('%H:%M:%S')}) ===")
    t0 = time.time()
    try:
        adata_m = adata.copy()
        bm = Benchmarker(
            adata_m,
            batch_key="batch",
            label_key="cell_type",
            embedding_obsm_keys=[name],
            n_jobs=N_JOBS,          # 现在 N_JOBS 最多为 2
        )
        bm.benchmark()
        r = bm.get_results()
        r.insert(0, 'method', name)
        print(f"  [{name}] 完成, 用时 {(time.time()-t0)/3600:.2f}h")
        # 追加保存
        if os.path.exists(PARTIAL):
            old = pd.read_csv(PARTIAL)
            new = pd.concat([old, r], ignore_index=True)
        else:
            new = r
        new.to_csv(PARTIAL, index=False)
        print(f"  [{name}] 结果已保存到 partial")
        del adata_m, bm; gc.collect()
    except Exception as e:
        print(f"  [{name}] 评估失败: {e}")
        import traceback; traceback.print_exc()

# ---------- 5. 合并 + 热图 ----------
print("\n[5/5] 合并结果 + 热图 ...")
if not os.path.exists(PARTIAL):
    print("  无任何结果, 退出")
    sys.exit(1)

df = pd.read_csv(PARTIAL)
if 'method' not in df.columns:
    print("  partial 缺 method 列, 退出"); sys.exit(1)
df = df.drop_duplicates(subset='method', keep='last')
df = df.set_index('method')

# 排名
if 'Total' in df.columns:
    df = df.sort_values('Total', ascending=False)
df.to_csv(FINAL, index=True)
print("\n=== 结果汇总 ===")
print(df.to_string())
print(f"已保存: {FINAL}")

# 热图
def plot_benchmark_heatmap(df, out_path):
    batch_metrics = ['PCR comparison', 'Graph connectivity', 'iLISI', 'kBET', 'BRAS']
    bio_metrics = ['Isolated labels', 'KMeans NMI', 'KMeans ARI', 'Silhouette label', 'cLISI']
    agg_metrics = ['Batch correction', 'Bio conservation', 'Total']
    col_order = [c for c in batch_metrics + bio_metrics + agg_metrics if c in df.columns]
    df_plot = df.sort_values('Total', ascending=False) if 'Total' in df.columns else df
    methods = list(df_plot.index)
    data = df_plot[col_order].values.astype(float)

    fig, ax = plt.subplots(figsize=(11, 0.45 * len(methods) + 2.5), dpi=200)
    im = ax.imshow(data, cmap='viridis', aspect='auto', vmin=0, vmax=1)
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels(col_order, rotation=45, ha='right', fontsize=9)
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels(methods, fontsize=10)
    ax.tick_params(length=0)
    n1 = len(batch_metrics); n2 = n1 + len(bio_metrics)
    for xpos in [n1 - 0.5, n2 - 0.5]:
        ax.axvline(x=xpos, color='white', linewidth=1.6)
    for i in range(len(methods)):
        for j in range(len(col_order)):
            v = data[i, j]
            if np.isnan(v):
                continue
            color = 'white' if v < 0.55 else 'black'
            ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=7, color=color)
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label('Score', fontsize=9)
    cbar.ax.tick_params(labelsize=8)
    ax.set_title(f'scIB Benchmarker — batch: {BATCH_KEY} (7 methods)', fontsize=12, pad=12)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f"  热图已保存: {out_path}")

os.makedirs(f"{BASE}/results/figures", exist_ok=True)
try:
    plot_benchmark_heatmap(df, f"{BASE}/results/figures/benchmark_heatmap_{BATCH_KEY}.png")
except Exception as e:
    print(f"  热图失败: {e}")
    import traceback; traceback.print_exc()

print("\n=== 全部完成 ===")
print(f"时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")