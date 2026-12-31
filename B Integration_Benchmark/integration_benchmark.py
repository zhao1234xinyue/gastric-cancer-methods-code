#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Batch-effect benchmarking and integration for scRNA-seq / snRNA-seq data.
Submission version: one self-contained script corresponding to Methods 2-3.
Figure correspondence: Extended Data Fig. S1b (scIB 7-method benchmark heatmap).
Diagnostic UMAP panels (umap_by_batch.png / umap_by_celltype.png) are not
included in the final figures.

All seven integration representations are compared under ONE shared batch
definition, constructed before HVG selection and passed identically to every
method that accepts a batch argument:
    _batch_combined = orig.ident + "_" + Datasets_type
    (sample batch x scRNA/snRNA platform batch)

    Uncorrected, Harmony, BBKNN, scVI, scANVI, Seurat RPCA, FastMNN.
Integration quality is assessed with scib_metrics.Benchmarker against the same
shared batch definition. Overall score = 0.4 * batch correction +
0.6 * biological conservation.

Notes
-----
1. Seurat RPCA and FastMNN are computed in R by seurat_rpca.R and fastmnn.R
   in the same directory. Both R scripts use the identical _batch_combined
   definition and the same Singlet barcode whitelist. This Python script only
   reads their pre-computed embeddings from CSV files.
2. BBKNN modifies the neighbourhood graph rather than X_pca. Its
   batch-balanced kNN graph is converted into a 50-dimensional representation
   by Laplacian eigenmaps so that the six embedding-based methods and BBKNN
   are compared on comparable representations.
3. Scanorama is not part of the final benchmark and is excluded here.
4. RPCA and FastMNN embeddings are loaded first and aligned to one common
   barcode set in a single step before evaluation.

Reproduction order
------------------
  Rscript seurat_rpca.R    -> results/SeuratRPCA_emb.csv
  Rscript fastmnn.R        -> results/FastMNN_emb.csv
  python ../C Clustering_Annotation/clustering_annotation.py  -> stage-1 major labels
  python integration_benchmark.py

Environment variables
---------------------
BATCH_BENCHMARK_DIR : working directory (default: current directory)
BATCH_KEYS          : comma-separated technical batch columns
                      (default: orig.ident,Datasets_type)
COMBINED_BATCH_KEY  : shared batch column name (default: _batch_combined)
BATCH_KEY           : optional override for the scIB evaluation batch only
                      (default: _batch_combined; integration always uses
                      COMBINED_BATCH_KEY)
BENCH_BATCH_LABEL   : label printed in the heatmap title
                      (default: orig.ident x Datasets_type)
NJOBS               : Benchmarker jobs (default: 2, capped at 2)
"""

import os
import sys
import time
import gc
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
BASE = os.environ.get("BATCH_BENCHMARK_DIR", os.getcwd())
DATA_DIR = os.path.join(BASE, "data")
RES_DIR = os.path.join(BASE, "results")
FIG_DIR = os.path.join(RES_DIR, "figures")
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

BATCH_KEYS = [
    c.strip() for c in os.environ.get("BATCH_KEYS", "orig.ident,Datasets_type").split(",")
    if c.strip()
]
COMBINED_BATCH_KEY = os.environ.get("COMBINED_BATCH_KEY", "_batch_combined")
# One shared batch key for all seven methods, both during integration and
# during scIB batch-correction scoring.
BATCH_KEY = COMBINED_BATCH_KEY
BATCH_KEY2 = COMBINED_BATCH_KEY
BENCH_BATCH_KEY = os.environ.get("BATCH_KEY", COMBINED_BATCH_KEY)
BENCH_BATCH_LABEL = os.environ.get("BENCH_BATCH_LABEL", "orig.ident x Datasets_type")
# Reference annotation used ONLY for scIB biological-conservation scoring and
# UMAP colouring; never as an scVI/scANVI training input. It is the curated
# major cell-type annotation (Methods), i.e. the Stage-1 major-subtype labels.
EVAL_LABEL_KEY = os.environ.get("EVAL_LABEL_KEY", "celltype_major_scVI")
# Stage-1 major-subtype labels produced by C/Script1_clustering_annotation.py.
# scANVI is supervised only by these major-subtype labels, and celltype_L2 is
# generated afterwards by iterative scANVI-based subclustering and manual curation.
SCANVI_LABEL_KEY = os.environ.get("SCANVI_LABEL_KEY", "celltype_major_scVI")
N_JOBS = max(1, min(2, int(os.environ.get("NJOBS", "2"))))

METHODS = ["Uncorrected", "Harmony", "BBKNN", "scVI", "scANVI", "RPCA", "FastMNN"]

BATCH_METRICS = ["PCR comparison", "Graph connectivity", "iLISI", "kBET", "BRAS"]
BIO_METRICS = ["Isolated labels", "KMeans NMI", "KMeans ARI", "Silhouette label", "cLISI"]
AGG_METRICS = ["Batch correction", "Bio conservation", "Total"]

METHOD_GROUPS = {
    "Deep generative": ["scVI", "scANVI"],
    "Linear (embedding)": ["Harmony", "RPCA", "FastMNN"],
    "Graph-based": ["BBKNN"],
    "Baseline": ["Uncorrected"],
}
GROUP_COLORS = {
    "Deep generative": "#1D9E75",
    "Linear (embedding)": "#378ADD",
    "Graph-based": "#D4537E",
    "Baseline": "#888780",
}
METHOD_GROUP_MAP = {m: g for g, ms in METHOD_GROUPS.items() for m in ms}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# Section 1: preprocessing (Methods 2)
#   shared batch key -> normalize to 10,000 -> log1p -> 4,000 HVG
#   (seurat_v3, per combined batch) -> log_norm layer -> scale(max=10) -> 50 PCs
# ---------------------------------------------------------------------------
def make_combined_batch(obs):
    """Construct the single batch covariate shared by all seven methods."""
    if not BATCH_KEYS:
        raise ValueError("BATCH_KEYS must contain at least one technical batch column")
    for col in BATCH_KEYS:
        if col not in obs.columns:
            raise ValueError(f"Missing shared batch column '{col}' in adata.obs")
    parts = [
        obs[col].astype(str).replace({"nan": "NA", "None": "NA", "": "NA"})
        for col in BATCH_KEYS
    ]
    values = parts[0] if len(parts) == 1 else None
    for p in parts[1:]:
        values = values + "_" + p if values is not None else p
    return COMBINED_BATCH_KEY, np.asarray(values, dtype=object)


def load_and_preprocess():
    path = os.path.join(DATA_DIR, "merged_filtered.h5ad")
    log(f"Loading {path}")
    adata = sc.read_h5ad(path)
    log(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    ck, batch_vals = make_combined_batch(adata.obs)
    adata.obs[ck] = batch_vals
    sizes = adata.obs[ck].value_counts()
    sizes.to_csv(os.path.join(RES_DIR, "batch_level_sizes.csv"))
    log(f"  Shared batch key '{ck}' from {BATCH_KEYS}: {len(sizes)} levels")
    if len(sizes) < 2:
        raise RuntimeError("Only one combined batch level; benchmark is not defined")

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(
        adata, n_top_genes=4000, flavor="seurat_v3", batch_key=ck
    )
    adata = adata[:, adata.var["highly_variable"]].copy()
    adata.layers["log_norm"] = adata.X.copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, svd_solver="arpack")

    adata.obsm["Uncorrected"] = adata.obsm["X_pca"].copy()
    log(f"  Preprocessing done: {int(adata.var['highly_variable'].sum()):,} HVG, 50 PCs")
    return adata


# ---------------------------------------------------------------------------
# Section 2: integration methods (Methods 2)
#   Each function returns an embedding matrix aligned to adata.obs_names.
# ---------------------------------------------------------------------------
def run_harmony(adata):
    import harmonypy

    ho = harmonypy.run_harmony(
        adata.obsm["X_pca"].copy(),
        adata.obs,
        [COMBINED_BATCH_KEY],
        max_iter_harmony=10,
        theta=2.0,
        nclust=50,
        verbose=False,
    )
    # harmonypy 2.0 returns Z_corr with shape (n_cells, n_pcs)
    return np.asarray(ho.Z_corr)


def run_bbknn(adata, n_comps=50, seed=42):
    """Represent the BBKNN batch-balanced kNN graph as a 50-D spectral embedding.

    BBKNN modifies the neighbourhood graph rather than X_pca (Polański et al.,
    Bioinformatics 2019). Returning X_pca would make BBKNN numerically identical
    to Uncorrected in all embedding-based scIB metrics. Laplacian eigenmaps
    (Belkin & Niyogi, Neural Computation 2003) maps the symmetric normalised
    BBKNN graph into a Euclidean space comparable with the other six methods.
    """
    import bbknn
    import scipy.sparse as sp
    from scipy.sparse.linalg import eigsh

    adata_b = adata.copy()
    bbknn.bbknn(adata_b, batch_key=COMBINED_BATCH_KEY, n_pcs=50)
    if "connectivities" not in adata_b.obsp:
        raise RuntimeError("bbknn did not write obsp['connectivities']")

    W = sp.csr_matrix(adata_b.obsp["connectivities"], dtype=np.float64)
    W = ((W + W.T) * 0.5).tocsr()
    W.setdiag(0.0)
    W.eliminate_zeros()
    n = W.shape[0]
    deg = np.asarray(W.sum(axis=1)).ravel()
    if np.any(deg <= 0):
        raise RuntimeError("BBKNN graph contains isolated cells; check batch definition")

    inv_sqrt = 1.0 / np.sqrt(deg)
    S = sp.diags(inv_sqrt) @ W @ sp.diags(inv_sqrt)
    k = min(n_comps + 1, n - 2)
    rng = np.random.default_rng(seed)
    v0 = rng.normal(size=n)
    try:
        vals, vecs = eigsh(S, k=k, which="LA", tol=1e-4, maxiter=5000, v0=v0)
    except Exception as exc:
        raise RuntimeError(f"Laplacian eigenmaps of BBKNN graph failed: {exc}") from exc

    order = np.argsort(vals)[::-1]
    emb = vecs[:, order][:, 1:] * inv_sqrt[:, None]  # drop trivial eigenvector
    sd = emb.std(axis=0)
    sd[sd == 0] = 1.0
    emb = (emb - emb.mean(axis=0)) / sd
    if emb.shape[1] < n_comps:
        emb = np.hstack([emb, np.zeros((n, n_comps - emb.shape[1]), dtype=emb.dtype)])
    log(f"  [BBKNN] graph spectral embedding {emb.shape[0]:,} x {emb.shape[1]}")
    del adata_b, W, S
    gc.collect()
    return emb.astype(np.float32)


def run_scvi(adata):
    import scvi

    scvi.settings.seed = 42
    adata_s = adata.copy()
    scvi.model.SCVI.setup_anndata(
        adata_s, batch_key=COMBINED_BATCH_KEY, layer="counts"
    )
    model = scvi.model.SCVI(adata_s, n_latent=30, n_layers=2, n_hidden=128)
    model.train(
        max_epochs=100,
        early_stopping=True,
        early_stopping_patience=15,
        plan_kwargs={"lr": 1e-3},
    )
    emb = model.get_latent_representation()
    model.save(os.path.join(RES_DIR, "models", "scvi"), overwrite=True)
    del model
    gc.collect()
    return np.asarray(emb)


def run_scanvi(adata):
    import scvi

    scvi.settings.seed = 42
    adata_a = adata.copy()
    if SCANVI_LABEL_KEY not in adata_a.obs:
        raise ValueError(
            f"Missing Stage-1 major-subtype labels '{SCANVI_LABEL_KEY}'. "
            "Run C/Script1_clustering_annotation.py first."
        )
    scvi_model = scvi.model.SCVI.load(
        os.path.join(RES_DIR, "models", "scvi"), adata_a
    )
    model = scvi.model.SCANVI.from_scvi_model(
        scvi_model,
        unlabeled_category="Unknown",
        labels_key=SCANVI_LABEL_KEY,
    )
    model.train(max_epochs=50, early_stopping=True, early_stopping_patience=10)
    emb = model.get_latent_representation()
    del model, scvi_model
    gc.collect()
    return np.asarray(emb)


def load_r_embedding(adata, method):
    """Read an R-produced embedding CSV without subsetting adata.

    Returns a DataFrame indexed by string barcodes, or None if unavailable.
    """
    filename = "SeuratRPCA_emb.csv" if method == "RPCA" else "FastMNN_emb.csv"
    path = os.path.join(RES_DIR, filename)
    if not os.path.exists(path):
        log(f"  [{method}] {filename} not found, excluded from this run")
        return None
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(str)
    df = df[~df.index.duplicated(keep="first")]
    log(f"  [{method}] loaded {len(df):,} barcodes from {filename}")
    return df


def compute_embeddings(adata):
    """Compute or load every representation, aligning all to one barcode set."""
    embeddings = {"Uncorrected": np.asarray(adata.obsm["X_pca"])}

    log("Harmony")
    embeddings["Harmony"] = run_harmony(adata)

    log("BBKNN (graph -> Laplacian eigenmaps)")
    embeddings["BBKNN"] = run_bbknn(adata)

    log("scVI")
    embeddings["scVI"] = run_scvi(adata)

    log("scANVI (supervised by Stage-1 major subtypes)")
    embeddings["scANVI"] = run_scanvi(adata)

    # Load BOTH R embeddings first, then align ONCE to their intersection with
    # adata.obs_names. A single alignment prevents row-order drift when RPCA and
    # FastMNN have different barcode sets, and never skips a loaded method.
    r_dfs = {}
    for method in ["RPCA", "FastMNN"]:
        log(method)
        df = load_r_embedding(adata, method)
        if df is not None:
            r_dfs[method] = df

    if r_dfs:
        shared = set(adata.obs_names.astype(str))
        for df in r_dfs.values():
            shared &= set(df.index)
        common = pd.Index(
            [b for b in adata.obs_names.astype(str) if b in shared],
            name=adata.obs_names.name,
        )
        if len(common) == 0:
            raise RuntimeError("No shared barcodes across R embeddings and adata")
        if len(common) < adata.n_obs:
            keep = adata.obs_names.astype(str).get_indexer(common)
            log(f"  Aligning all embeddings to {len(common):,} shared barcodes")
            adata = adata[common].copy()
            for k in list(embeddings.keys()):
                embeddings[k] = np.asarray(embeddings[k])[keep]
        for method, df in r_dfs.items():
            embeddings[method] = df.loc[list(common)].values.astype(np.float32)
        log(f"  R embeddings aligned: {', '.join(r_dfs.keys())}")
    else:
        log("  WARNING: neither RPCA nor FastMNN CSV found; benchmark has 5 methods")

    for k, v in embeddings.items():
        if np.asarray(v).shape[0] != adata.n_obs:
            raise RuntimeError(
                f"Embedding '{k}' has {np.asarray(v).shape[0]} rows, expected {adata.n_obs}"
            )
    return adata, embeddings


# ---------------------------------------------------------------------------
# Section 3: benchmarking (Methods 2)
#   scib_metrics.Benchmarker, one representation at a time, incremental save
# ---------------------------------------------------------------------------
def evaluate(adata, embeddings):
    from scib_metrics.benchmark import Benchmarker

    adata = adata.copy()
    batch_col = adata.obs[BENCH_BATCH_KEY]
    adata.obs["batch"] = batch_col.astype(str).fillna("NA")
    adata.obs["cell_type"] = adata.obs[EVAL_LABEL_KEY].astype(str)

    for name, emb in embeddings.items():
        if emb.shape[0] == adata.n_obs:
            adata.obsm[name] = emb

    partial = os.path.join(RES_DIR, "benchmark_partial_sample_x_platform.csv")
    done = set()
    if os.path.exists(partial):
        try:
            done = set(pd.read_csv(partial)["method"])
            log(f"Resume: {len(done)} methods already evaluated")
        except Exception:
            done = set()

    rows = []
    for name in [m for m in METHODS if m in embeddings]:
        if name in done:
            log(f"  [{name}] already evaluated, skipped")
            continue
        log(f"  Evaluating {name}")
        t0 = time.time()
        try:
            bm = Benchmarker(
                adata,
                batch_key="batch",
                label_key="cell_type",
                embedding_obsm_keys=[name],
                n_jobs=N_JOBS,
            )
            bm.benchmark()
            result = bm.get_results()
            # get_results() uses method names as the row index.
            row = result.loc[name].to_dict() if name in result.index else dict(result.iloc[0])
            row["method"] = name
            rows.append(row)
            log(f"  [{name}] done in {(time.time() - t0) / 60:.1f} min")
            del bm
            gc.collect()
        except Exception as exc:
            log(f"  [{name}] failed: {exc}")

    if rows:
        new = pd.DataFrame(rows)
        if os.path.exists(partial):
            old = pd.read_csv(partial)
            new = pd.concat([old, new], ignore_index=True)
        new = new.drop_duplicates(subset="method", keep="last")
        new.to_csv(partial, index=False)
        log(f"Saved {partial}")

    if not os.path.exists(partial):
        log("No benchmark results available")
        return None

    df = pd.read_csv(partial).drop_duplicates(subset="method", keep="last")
    if "Batch correction" in df and "Bio conservation" in df:
        df["Overall score"] = (
            0.4 * df["Batch correction"] + 0.6 * df["Bio conservation"]
        )
    if "Total" in df.columns:
        df = df.sort_values("Total", ascending=False)
    final = os.path.join(RES_DIR, "benchmark_summary_sample_x_platform.csv")
    df.to_csv(final, index=False)
    log(f"Saved {final}")
    return df


# ---------------------------------------------------------------------------
# Section 4: figures
# ---------------------------------------------------------------------------
def plot_umap(adata, embeddings):
    """UMAP colored by batch and by cell type, one panel per method."""
    methods = [m for m in METHODS if m in embeddings]
    ncol = min(len(methods), 4)
    nrow = int(np.ceil(len(methods) / ncol))

    for color, suffix in [(COMBINED_BATCH_KEY, "batch"), (EVAL_LABEL_KEY, "celltype")]:
        pal = None  # scanpy default categorical palette
        fig, axes = plt.subplots(nrow, ncol, figsize=(4.5 * ncol, 4.5 * nrow))
        axes = np.atleast_1d(axes).flatten()
        for ax, name in zip(axes, methods):
            cur = adata.copy()
            cur.obsm["X_umap_plot"] = np.asarray(embeddings[name])
            sc.pp.neighbors(cur, use_rep="X_umap_plot", n_neighbors=15)
            sc.tl.umap(cur)
            sc.pl.umap(
                cur, color=color, ax=ax, title=name, show=False,
                legend_loc="none" if suffix == "celltype" else "right margin",
                legend_fontsize=4, palette=pal, frameon=False, size=2,
            )
            del cur
            gc.collect()
        for ax in axes[len(methods):]:
            ax.axis("off")
        fig.tight_layout()
        out = os.path.join(FIG_DIR, f"umap_by_{suffix}.png")
        fig.savefig(out, dpi=150, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        log(f"Saved {out}")


def plot_benchmark_heatmap(df):
    """Compact scIB heatmap with method-group color bar (plot_benchmark_v3 style)."""
    df = df.rename(columns={"KBET": "kBET", "Kbet": "kBET", "kbet": "kBET"})
    if "method" in df.columns:
        df = df.set_index("method")
    for col in df.columns:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    col_order = [c for c in BATCH_METRICS + BIO_METRICS + AGG_METRICS if c in df.columns]
    if "Total" in df.columns:
        df = df.sort_values("Total", ascending=False)
    methods = list(df.index)
    data = df[col_order].values.astype(float)

    cell_w, cell_h = 0.42, 0.42
    fig_w = 1.55 + len(col_order) * cell_w + 0.6
    fig_h = 1.05 + len(methods) * cell_h + 1.15
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=200)
    im = ax.imshow(data, cmap="viridis", aspect="auto", vmin=0, vmax=1)
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels(col_order, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels(methods, fontsize=8)
    ax.tick_params(length=0)

    n1 = len(BATCH_METRICS)
    n2 = n1 + len(BIO_METRICS)
    for xpos in [n1 - 0.5, n2 - 0.5]:
        ax.axvline(x=xpos, color="white", linewidth=2.0)
    for i in range(len(methods)):
        for j in range(len(col_order)):
            v = data[i, j]
            if np.isnan(v):
                continue
            ax.text(
                j, i, f"{v:.2f}", ha="center", va="center",
                fontsize=6.5, color="white" if v < 0.55 else "black",
            )

    pos = ax.get_position()
    ax_grp = fig.add_axes([pos.x0 - 0.028, pos.y0, 0.018, pos.height])
    ax_grp.set_xlim(0, 1)
    ax_grp.set_ylim(-0.5, len(methods) - 0.5)
    ax_grp.axis("off")
    from matplotlib.patches import Rectangle
    for i, m in enumerate(methods):
        color = GROUP_COLORS[METHOD_GROUP_MAP.get(m, "Baseline")]
        ax_grp.add_patch(Rectangle((0, i - 0.46), 1, 0.92,
                                   facecolor=color, edgecolor="none"))
    ax_grp.invert_yaxis()

    cbar = fig.colorbar(im, ax=ax, fraction=0.028, pad=0.02)
    cbar.set_label("Score", fontsize=7)
    cbar.ax.tick_params(labelsize=6)
    ax.set_title(
        f"scIB Benchmarker - batch: {BENCH_BATCH_LABEL} ({len(methods)} methods)",
        fontsize=10, pad=8,
    )
    handles = [
        plt.Rectangle((0, 0), 1, 1, facecolor=c, label=g)
        for g, c in GROUP_COLORS.items()
        if any(METHOD_GROUP_MAP.get(m) == g for m in methods)
    ]
    ax.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.06),
        ncol=len(handles), frameon=False, fontsize=6.5,
    )
    out = os.path.join(FIG_DIR, "benchmark_heatmap_sample_x_platform.png")
    fig.savefig(out, bbox_inches="tight", facecolor="white", dpi=200)
    plt.close(fig)
    log(f"Saved {out}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    log(f"Working directory: {BASE}")
    log(f"Benchmark batch key: {BENCH_BATCH_KEY}")
    adata = load_and_preprocess()
    adata, embeddings = compute_embeddings(adata)

    # obs metadata snapshot: used by downstream plotting without reloading h5ad.
    adata.obs.to_csv(os.path.join(RES_DIR, "obs_meta.csv"))

    np.savez_compressed(
        os.path.join(RES_DIR, "integration_embeddings.npz"),
        barcodes=np.asarray(adata.obs_names),
        **embeddings,
    )
    log(f"Saved {len(embeddings)} embeddings")

    df = evaluate(adata, embeddings)
    if df is not None:
        plot_benchmark_heatmap(df)
    plot_umap(adata, embeddings)
    log("All done")


if __name__ == "__main__":
    main()
