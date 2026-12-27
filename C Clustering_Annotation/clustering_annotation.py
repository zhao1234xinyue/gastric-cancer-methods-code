#!/usr/bin/env python
# Stage 1: major cell-subtype clustering and annotation in the unsupervised scVI latent space.
# Figure correspondence: Extended Data Fig. S1a (provides the scVI UMAP
# embedding and Stage-1 major-subtype labels; the two-panel scRNA/snRNA
# UMAP figure itself is not saved by this script).
# Environment: Python 3, scanpy, scvi-tools, leidenalg.

import os
import numpy as np
import pandas as pd
import scanpy as sc

SRC = os.environ.get("INTEGRATED_H5AD", "integrated.h5ad")
OUT = os.environ.get("ANNOTATION_OUT", "annotation_out")
LATENT = os.environ.get("LATENT_KEY", "X_scVI")  # 30-dim unsupervised scVI latent
os.makedirs(OUT, exist_ok=True)

MARKERS = {
    "GMC": ["PGC","LIPF", "LYZ", "REG1A","MUC6"],
    "PMC": ["GKN1", "TFF1","GKN2","PSCA","MUC5AC"],
    "Enteroendocrine": ["GAST", "SST", "CHRL", "CHGA","PCSK1N"],
    "PC": ["HIST1H4C", "MKI67", "STMN1", "CENPF","TOP2A"],
    "Cancer cell": ["FABP1", "PHGR1", "RBP2", "REG4","FABP2"],
    "T cell": ["CD3D", "CD2", "IL7R", "CCL5","TRBC2"],
    "B cell": ["MS4A1", "CD79A", "CD74", "CD83","HLA-DRA"],
    "Plasma": ["IGHA1", "IGJ", "IGLC2", "IGKC","IGLL5"],
    "NK": ["GNLY", "NKG7", "KLRD1","GZMA","GZMB"],
    "Macrophage": ["CXCL8", "S100A9", "S100A8", "IL1B","G0S2"],
    "Fibroblast": ["CFD", "DCN", "MGP", "LUM","COL1A1"],
    "SMC": ["RGS5", "IGFBP7", "ACTA2", "MYL9","TAGLN"],
    "Endothelial": ["SPARCL1", "CLDN5", "GNG11", "RAMP2","PLVAP"],
    "Mast cell": ["TPSAB1", "TPSB2",  "CPA3", "MS4A2","GATA2"],
}

adata = sc.read_h5ad(SRC)

use_rep = LATENT if LATENT in adata.obsm else "X_emb"
sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=15, key_added="scvi_nn")
sc.tl.umap(adata, neighbors_key="scvi_nn", random_state=42)
sc.tl.leiden(adata, resolution=0.6, key_added="leiden_scVI", neighbors_key="scvi_nn")

# Marker scores: per-gene z-score, then mean across markers of each major cell type.
present = sorted({g for genes in MARKERS.values() for g in genes if g in adata.var_names})
X = adata[:, present].layers.get("log_norm", adata[:, present].X)
X = np.asarray(X.todense() if hasattr(X, "todense") else X)
gidx = {g: i for i, g in enumerate(present)}

scores = pd.DataFrame(index=adata.obs_names)
for ctype, genes in MARKERS.items():
    use = [g for g in genes if g in gidx]
    if not use:
        continue
    vals = X[:, [gidx[g] for g in use]]
    z = (vals - vals.mean(axis=0)) / (vals.std(axis=0) + 1e-8)
    scores[ctype] = z.mean(axis=1)

scores["leiden"] = adata.obs["leiden_scVI"].astype(str).values
major_map = scores.groupby("leiden").mean(numeric_only=True).idxmax(axis=1).to_dict()
adata.obs["celltype_major_scVI"] = adata.obs["leiden_scVI"].astype(str).map(major_map).astype(str)

adata.write_h5ad(os.path.join(OUT, "annotated.h5ad"))
adata.obs[["leiden_scVI", "celltype_major_scVI"]].to_csv(os.path.join(OUT, "major_annotation.csv"))
