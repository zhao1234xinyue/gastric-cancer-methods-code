#!/usr/bin/env python
# Script 1: Clustering and marker-based annotation on the integrated latent space.
# Corresponds to Methods section 3.
# Environment: Python 3, scanpy, scvi-tools, leidenalg.

import os
import numpy as np
import pandas as pd
import scanpy as sc

SRC = os.environ.get("INTEGRATED_H5AD", "integrated.h5ad")
OUT = os.environ.get("ANNOTATION_OUT", "annotation_out")
LATENT = os.environ.get("LATENT_KEY", "X_scanvi")  # falls back to X_emb if absent
os.makedirs(OUT, exist_ok=True)

# Final v15 marker panel used for the main dotplot and Methods section 3.
MARKERS = {
    "GMC": ["MUC6", "LIPF"],
    "PMC": ["GKN1", "TFF1", "MUC5AC"],
    "Enteroendocrine": ["CHGA", "CHGB", "SCG2", "SCG5"],
    "PC": ["MKI67", "STMN1", "TOP2A"],
    "Cancer cell": ["KRT17", "OLFM4", "CEACAM5"],
    "T cell": ["CD3D", "CD2", "CD3E"],
    "B cell": ["MS4A1", "CD79A", "CD74", "HLA-DRA"],
    "Plasma": ["JCHAIN", "MZB1", "SDC1"],
    "NK": ["GNLY", "NKG7", "KLRD1", "GZMB"],
    "Macrophage": ["CD68", "CD163", "MRC1", "CSF1R", "C1QA", "C1QB", "C1QC", "APOE"],
    "Fibroblast": ["LUM", "DCN", "COL1A2", "COL1A1", "COL3A1"],
    "SMC": ["MYL9", "CALD1", "ACTA2", "TPM2", "TAGLN"],
    "Endothelial": ["CLDN5", "EMCN", "VWF", "RAMP2", "PLVAP"],
    "Mast cell": ["TPSAB1", "CPA3", "MS4A2", "GATA2"],
}

adata = sc.read_h5ad(SRC)

# Use the label-independent integrated representation.
use_rep = LATENT if LATENT in adata.obsm else "X_emb"
sc.pp.neighbors(adata, use_rep=use_rep, n_neighbors=15)
sc.tl.umap(adata, random_state=42)
sc.tl.leiden(adata, resolution=0.6, key_added="leiden")

# Marker scores: per-gene z-score, then mean across markers of each cell type.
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

# Assign each Leiden cluster to its highest-scoring cell type.
scores["leiden"] = adata.obs["leiden"].astype(str).values
cluster_scores = scores.groupby("leiden").mean(numeric_only=True)
annot = cluster_scores.idxmax(axis=1).to_dict()
adata.obs["celltype"] = adata.obs["leiden"].astype(str).map(annot).astype(str)

adata.write_h5ad(os.path.join(OUT, "annotated.h5ad"))
adata.obs[["leiden", "celltype"]].to_csv(os.path.join(OUT, "cell_annotation.csv"))
