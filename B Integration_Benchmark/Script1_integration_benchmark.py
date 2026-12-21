#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Batch-effect benchmarking and integration for scRNA-seq / snRNA-seq data.
Submission version: one self-contained script corresponding to Methods 2-3.

Seven integration representations are compared:
    Uncorrected, Harmony, BBKNN, scVI, scANVI, Seurat RPCA, FastMNN.
Integration quality is assessed with scib_metrics.Benchmarker.
Overall score = 0.4 * batch correction + 0.6 * biological conservation.

Notes
-----
1. Seurat RPCA and FastMNN are computed in R by separate scripts
   (seurat_rpca.R and fastmnn.R in the same directory). This Python script
   only reads their pre-computed embeddings from CSV files; the R code is
   deliberately kept separate and is NOT embedded here.
2. Scanorama is not part of the final benchmark and is excluded here.
3. Each method is wrapped in an independent function so that steps can be
   run selectively on an HPC node with limited wall time.

Reproduction order
------------------
  Rscript seurat_rpca.R    -> results/SeuratRPCA_emb.csv
  Rscript fastmnn.R        -> results/FastMNN_emb.csv
  python batch_benchmark_submission.py

Environment variables
---------------------
BATCH_BENCHMARK_DIR : working directory (default: current directory)
BATCH_KEY           : batch column for benchmarking (default: Datasers_type)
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

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
BASE = os.environ.get("BATCH_BENCHMARK_DIR", os.getcwd())
DATA_DIR = os.path.join(BASE, "data")
RES_DIR = os.path.join(BASE, "results")
FIG_DIR = os.path.join(RES_DIR, "figures")
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

BATCH_KEY = "orig.ident"
BATCH_KEY2 = "Datasers_type"
LABEL_KEY = "celltype_L2"
BENCH_BATCH_KEY = os.environ.get("BATCH_KEY", BATCH_KEY2)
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
#   counts layer -> normalize to 10,000 -> log1p -> 4,000 HVG (seurat_v3,
#   per orig.ident) -> log_norm layer -> scale(max=10) -> 50 PCs
# ---------------------------------------------------------------------------
def load_and_preprocess():
    path = os.path.join(DATA_DIR, "merged_filtered.h5ad")
    log(f"Loading {path}")
    adata = sc.read_h5ad(path)
    log(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(
        adata, n_top_genes=4000, flavor="seurat_v3", batch_key=BATCH_KEY
    )
    adata = adata[:, adata.var["highly_variable"]].copy()
    adata.layers["log_norm"] = adata.X.copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=50, svd_solver="arpack")

    adata.obs["_batch_combined"] = (
        adata.obs[BATCH_KEY].astype(str) + "_" + adata.obs[BATCH_KEY2].astype(str)
    )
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
        [BATCH_KEY, BATCH_KEY2],
        max_iter_harmony=10,
        theta=2.0,
        nclust=50,
        verbose=False,
    )
    # harmonypy 2.0 returns Z_corr with shape (n_cells, n_pcs)
    return np.asarray(ho.Z_corr)


def run_bbknn(adata):
    import bbknn

    adata_b = adata.copy()
    bbknn.bbknn(adata_b, batch_key=BATCH_KEY, n_pcs=50)
    # BBKNN modifies the neighborhood graph, not the embedding;
    # the PCA coordinates are used as the representation for benchmarking.
    return np.asarray(adata_b.obsm["X_pca"])


def run_scvi(adata):
    import scvi

    scvi.settings.seed = 42
    adata_s = adata.copy()
    scvi.model.SCVI.setup_anndata(
        adata_s, batch_key="_batch_combined", layer="counts"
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
    scvi_model = scvi.model.SCVI.load(
        os.path.join(RES_DIR, "models", "scvi"), adata_a
    )
    model = scvi.model.SCANVI.from_scvi_model(
        scvi_model,
        unlabeled_category="Unknown",
        labels_key=LABEL_KEY,
    )
    model.train(max_epochs=50, early_stopping=True, early_stopping_patience=10)
    emb = model.get_latent_representation()
    del model, scvi_model
    gc.collect()
    return np.asarray(emb)


def load_r_embedding(adata, method):
    """Read the CSV written by seurat_rpca.R / fastmnn.R (independent R scripts)."""
    filename = "SeuratRPCA_emb.csv" if method == "RPCA" else "FastMNN_emb.csv"
    path = os.path.join(RES_DIR, filename)
    if not os.path.exists(path):
        log(f"  [{method}] {filename} not found, skipped")
        return None
    df = pd.read_csv(path, index_col=0)
    common = adata.obs_names.intersection(df.index)
    if len(common) == 0:
        log(f"  [{method}] no shared barcodes, skipped")
        return None
    emb = df.loc[list(common)].values.astype(np.float32)
    log(f"  [{method}] loaded {len(common):,} cells")
    return emb, list(common)


def compute_embeddings(adata):
    """Compute or load every representation; return dict method -> matrix."""
    embeddings = {"Uncorrected": np.asarray(adata.obsm["X_pca"])}

    log("Harmony")
    embeddings["Harmony"] = run_harmony(adata)

    log("BBKNN")
    embeddings["BBKNN"] = run_bbknn(adata)

    log("scVI")
    embeddings["scVI"] = run_scvi(adata)

    log("scANVI (label-supervised, benchmark setting)")
    embeddings["scANVI"] = run_scanvi(adata)

    for method in ["RPCA", "FastMNN"]:
        log(method)
        loaded = load_r_embedding(adata, method)
        if loaded is None:
            continue
        emb, common = loaded
        if len(common) < adata.n_obs:
            # Align all embeddings to the shared barcode set.
            keep = [adata.obs_names.get_loc(b) for b in common]
            adata = adata[common].copy()
            for k in list(embeddings.keys()):
                if k in ["RPCA", "FastMNN"]:
                    continue
                embeddings[k] = np.asarray(embeddings[k])[keep]
        embeddings[method] = emb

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
    adata.obs["cell_type"] = adata.obs[LABEL_KEY].astype(str)

    for name, emb in embeddings.items():
        if emb.shape[0] == adata.n_obs:
            adata.obsm[name] = emb

    partial = os.path.join(RES_DIR, f"benchmark_partial_{BENCH_BATCH_KEY}.csv")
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
    final = os.path.join(RES_DIR, f"benchmark_summary_{BENCH_BATCH_KEY}.csv")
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

    for color, suffix in [("_batch_combined", "batch"), (LABEL_KEY, "celltype")]:
        fig, axes = plt.subplots(nrow, ncol, figsize=(4.5 * ncol, 4.5 * nrow))
        axes = np.atleast_1d(axes).flatten()
        for ax, name in zip(axes, methods):
            cur = adata.copy()
            cur.obsm["X_umap_plot"] = np.asarray(embeddings[name])
            sc.pp.neighbors(cur, use_rep="X_umap_plot", n_neighbors=15)
            sc.tl.umap(cur)
            sc.pl.umap(
                cur, color=color, ax=ax, title=name, show=False,
                legend_loc="none", frameon=False, size=2,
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
        f"scIB Benchmarker - batch: {BENCH_BATCH_KEY} ({len(methods)} methods)",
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
    out = os.path.join(FIG_DIR, f"benchmark_heatmap_{BENCH_BATCH_KEY}.png")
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
