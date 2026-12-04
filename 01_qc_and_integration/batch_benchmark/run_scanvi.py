# 独立脚本: scANVI (依赖 scVI 模型完成)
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

print("=== 独立 scANVI ===", flush=True)
adata = load_preprocess()

# 检查 scVI 模型是否存在
scvi_model_path = f"{BASE}/results/models/scvi/"
if not os.path.exists(scvi_model_path):
    print("ERROR: scVI 模型不存在, 请先运行 run_scvi.py", flush=True)
    sys.exit(1)

scvi.settings.seed = 42
model_s = scvi.model.SCVI.load(scvi_model_path, adata)
model_a = scvi.model.SCANVI.from_scvi_model(
    model_s,
    unlabeled_category='Unknown',
    labels_key='celltype_L2',
)
print("training scANVI (max_epochs=50)...", flush=True)
model_a.train(max_epochs=50, early_stopping=True, early_stopping_patience=10)

latent = model_a.get_latent_representation()
print(f"latent: {latent.shape}, NaN: {int(np.isnan(latent).sum())}", flush=True)
adata.obsm['X_emb'] = latent
adata.obsm['X_scANVI'] = latent
sc.pp.neighbors(adata, use_rep='X_emb')
sc.tl.umap(adata)
for res in [0.5, 1.0, 1.5]:
    sc.tl.leiden(adata, resolution=res, key_added=f'leiden_{res}')

model_a.save(f"{BASE}/results/models/scanvi/", overwrite=True)
adata.write_h5ad(f"{BASE}/results/scANVI_raw.h5ad")
print("scANVI 完成, 已保存 scANVI_raw.h5ad", flush=True)
