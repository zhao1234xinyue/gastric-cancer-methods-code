#!/usr/bin/env python
# Stage 2: scANVI major-subtype refinement built on the scVI-derived major labels.
# Figure correspondence: supports Extended Data Fig. S1b (scANVI row of the
# scIB 7-method benchmark heatmap) and the S1a / downstream cell-type structure;
# this script writes no standalone final figure.
# Environment: Python 3, scanpy, scvi-tools, leidenalg.
#
# scANVI is initialized from the trained scVI model and supervised by the Stage-1
# major cell-subtype labels (celltype_major_scVI), refining the cross-platform
# major-subtype representation. Fine cell-type annotation (celltype_L2) is
# performed iteratively within each major subtype in this scANVI latent space
# by repeated subclustering and marker-based manual curation (Methods).
# Batch definition: inherited from the loaded scVI model, which uses the same
# shared batch key _batch_combined = orig.ident_Datasets_type as the other six
# benchmark methods (integration_benchmark.py, seurat_rpca.R, fastmnn.R).

import os
import scanpy as sc
import scvi

H5AD = os.environ.get("ANNOTATED_H5AD", "annotation_out/annotated.h5ad")
SCVI_MODEL = os.environ.get("SCVI_MODEL", "models/scvi")
SCANVI_MODEL = os.environ.get("SCANVI_MODEL", "models/scanvi_major")
OUT = os.environ.get("REFINED_H5AD", "annotation_out/annotated_scanvi_major.h5ad")
MAJOR_KEY = os.environ.get("MAJOR_LABEL_KEY", "celltype_major_scVI")

scvi.settings.seed = 42
adata = sc.read_h5ad(H5AD)
adata.obs[MAJOR_KEY] = adata.obs[MAJOR_KEY].astype("object").fillna("Unknown")

model_s = scvi.model.SCVI.load(SCVI_MODEL, adata)
model_a = scvi.model.SCANVI.from_scvi_model(
    model_s,
    unlabeled_category="Unknown",
    labels_key=MAJOR_KEY,
)
model_a.train(max_epochs=50, early_stopping=True, early_stopping_patience=10)

latent = model_a.get_latent_representation()
adata.obsm["X_scANVI"] = latent
sc.pp.neighbors(adata, use_rep="X_scANVI", n_neighbors=15, key_added="scanvi_nn")
sc.tl.umap(adata, neighbors_key="scanvi_nn", random_state=42)
for res in [0.6, 1.0, 1.5]:
    sc.tl.leiden(adata, resolution=res, key_added=f"leiden_scANVI_{res}", neighbors_key="scanvi_nn")

model_a.save(SCANVI_MODEL, overwrite=True)
adata.write_h5ad(OUT)
