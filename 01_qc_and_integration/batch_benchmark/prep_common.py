# 共享预处理模块: 与 pipeline v5 完全一致的预处理流程
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '8')
os.environ.setdefault('OMP_NUM_THREADS', '8')
os.environ.setdefault('MKL_NUM_THREADS', '8')

import scanpy as sc
import numpy as np

BASE = "/public/home/HPC_USER/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"

def load_preprocess():
    """加载 merged_filtered.h5ad 并完成标准预处理, 返回含 layers 和 X_pca 的 adata"""
    adata = sc.read_h5ad(f"{BASE}/data/merged_filtered.h5ad")
    print(f"loaded: {adata.n_obs:,} x {adata.n_vars:,}", flush=True)
    # 原始 counts (scVI 用)
    adata.layers['counts'] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=4000, flavor='seurat_v3',
                                 batch_key='orig.ident')
    adata = adata[:, adata.var['highly_variable']].copy()
    # log-normalized 非负 (Scanorama 用)
    adata.layers['log_norm'] = adata.X.copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, svd_solver='arpack')
    adata.obs['_batch_combined'] = (adata.obs['orig.ident'].astype(str)
                                    + '_' + adata.obs['Datasers_type'].astype(str))
    print(f"preprocess done: {adata.n_obs:,} x {adata.n_vars:,}, layers: {list(adata.layers.keys())}", flush=True)
    return adata
