# 独立脚本: scVI 训练
# 修复: torch.set_num_threads(8) 防 segfault; layer='counts' 防 NaN; faulthandler 定位
import os, sys
os.environ['SLURM_NTASKS'] = '1'
os.environ['SLURM_NTASKS_PER_NODE'] = '1'
os.environ.setdefault('NUMBA_NUM_THREADS', '8')
os.environ.setdefault('OMP_NUM_THREADS', '8')
os.environ.setdefault('MKL_NUM_THREADS', '8')

import faulthandler
faulthandler.enable()

import torch
torch.set_num_threads(8)
import numpy as np
import scvi
scvi.settings.dl_num_workers = 0

from prep_common import load_preprocess, BASE
import scanpy as sc

print("=== 独立 scVI ===", flush=True)
adata = load_preprocess()

scvi.settings.seed = 42
scvi.model.SCVI.setup_anndata(adata, batch_key='_batch_combined', layer='counts')
model = scvi.model.SCVI(adata, n_latent=30, n_layers=2, n_hidden=128)
print("training scVI (max_epochs=100)...", flush=True)
model.train(max_epochs=100, early_stopping=True, early_stopping_patience=15,
            plan_kwargs={'lr': 1e-3})

latent = model.get_latent_representation()
print(f"latent: {latent.shape}, NaN: {int(np.isnan(latent).sum())}", flush=True)
adata.obsm['X_emb'] = latent
adata.obsm['X_scVI'] = latent
sc.pp.neighbors(adata, use_rep='X_emb')
sc.tl.umap(adata)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata, resolution=res, key_added=f'leiden_{res}')

import os as _os
_os.makedirs(f"{BASE}/results/models/scvi", exist_ok=True)
model.save(f"{BASE}/results/models/scvi/", overwrite=True)
adata.write_h5ad(f"{BASE}/results/scVI_raw.h5ad")
print("scVI 完成, 已保存 scVI_raw.h5ad", flush=True)
