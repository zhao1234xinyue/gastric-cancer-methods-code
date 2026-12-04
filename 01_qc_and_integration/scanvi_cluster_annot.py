#!/usr/bin/env python
# ============================================================
# 无标签 scVI latent (X_emb) 上的 Leiden 聚类 + 标志基因自动注释
# 数据: scVI_raw.h5ad (357314 cells, X_emb 30d, layers counts/log_norm)
# 注意: X_emb = scVI 无监督 latent, 训练未使用 celltype 标签 -> 无标签整合
# 输出: /var/tmp/scanvi_cluster_annot/
# ============================================================
import os, scanpy as sc, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
sc.settings.verbosity = 2

BASE = "/public/home/wangliang1_yc/Gastric-Cancer-single/好用的scRNA数据/scRNA_snRNA/batch_benchmark"
SRC  = f"{BASE}/results/scVI_raw.h5ad"
OUT  = "/public/home/wangliang1_yc/scanvi_cluster_annot_out"
os.makedirs(OUT, exist_ok=True)
RES_GRID = [0.2, 0.4, 0.6, 0.8, 1.0]
FINAL_RES = 0.6

types = {
  "GMC":            ["PGC","LIPF","LYZ","REG1A","MUC6"],
  "PMC":            ["GKN1","TFF1","GKN2","MUC5AC","PSCA"],
  "Enteroendocrine":["GAST","SST","GHRL","PCSK1N"],
  "Proliferating":  ["MKI67","STMN1","CENPF","TOP2A"],
  "Cancer/IM":      ["FABP1","RBP2","REG4","FABP2"],
  "Tcell":          ["IL7R","CD3D","CCL5","CD2","TRBC2"],
  "Bcell":          ["MS4A1","HLA-DRA","CD74","CD79A","CD83"],
  "Plasma":         ["IGJ","IGLC2","IGKC","IGLL5","IGHA1"],
  "NK":             ["GNLY","NKG7","KLRD1","GZMB","GZMA"],
  "Macrophage":     ["CXCL8","S100A9","S100A8","G0S2","IL1B"],
  "Fibroblast":     ["DCN","CFD","MGP","LUM","COL1A1"],
  "SMC":            ["TAGLN","RGS5","ACTA2","IGFBP7","MYL9"],
  "Endothelial":    ["PLVAP","SPARCL1","CLDN5","GNG11","RAMP2"],
  "Mastcell":       ["TPSAB1","TPSB2","CPA3","MS4A2","GATA2"],
}

print("[1] loading h5ad", flush=True)
adata = sc.read_h5ad(SRC)
print("  shape", adata.shape, "obsm", list(adata.obsm.keys()), flush=True)

# ---- 以 scVI 无监督 latent 为整合表示 ----
adata.obsm["X_scanvi"] = adata.obsm["X_emb"].copy()
sc.pp.neighbors(adata, use_rep="X_scanvi", n_neighbors=15, key_added="scanvi_nn")
sc.tl.umap(adata, neighbors_key="scanvi_nn", random_state=42)
print("[2] neighbors + umap done", flush=True)

# ---- resolution 网格 ----
rows=[]
for r in RES_GRID:
    sc.tl.leiden(adata, resolution=r, neighbors_key="scanvi_nn", key_added=f"leiden_r{str(r).replace('.','')}", random_state=42, flavor="igraph", n_iterations=2)
    n = adata.obs[f"leiden_r{str(r).replace('.','')}"].nunique()
    rows.append((r, int(n)))
    print(f"  resolution {r}: {n} clusters", flush=True)
pd.DataFrame(rows, columns=["resolution","n_clusters"]).to_csv(f"{OUT}/resolution_scan.csv", index=False)

# ---- 最终聚类 ----
key = f"leiden_r{str(FINAL_RES).replace('.','')}"
adata.obs["leiden"] = adata.obs[key].copy()
print(f"[3] final leiden (res={FINAL_RES}): {adata.obs['leiden'].nunique()} clusters", flush=True)

# ---- 标志基因打分 (log_norm) ----
print("[4] marker scoring", flush=True)
markers = sorted({g for v in types.values() for g in v})
present = [g for g in markers if g in adata.var_names]
missing = [g for g in markers if g not in adata.var_names]
print("  markers present", len(present), "/", len(markers), "missing:", missing, flush=True)
sub = adata[:, present]
X = sub.layers["log_norm"]
if hasattr(X, "todense"):
    Xd = np.asarray(X.todense())
else:
    Xd = np.asarray(X)
gene_idx = {g: i for i, g in enumerate(present)}
score = pd.DataFrame(index=adata.obs_names)
for t, gl in types.items():
    gl2 = [g for g in gl if g in gene_idx]
    if not gl2:
        continue
    vals = Xd[:, [gene_idx[g] for g in gl2]]
    # z-score per gene across cells, then mean per type
    z = (vals - vals.mean(axis=0)) / (vals.std(axis=0) + 1e-8)
    score[t] = z.mean(axis=1)
score["leiden"] = adata.obs["leiden"].values
score.to_csv(f"{OUT}/celltype_scores.csv")

# cluster-level mean score
cl_score = score.groupby("leiden").mean(numeric_only=True)
cl_score.to_csv(f"{OUT}/cluster_mean_scores.csv")

# ---- 自动注释: 每个 cluster 取最高分类型 ----
type_cols = [c for c in cl_score.columns]
annot_map = cl_score[type_cols].idxmax(axis=1).to_dict()
adata.obs["celltype_auto"] = adata.obs["leiden"].map(annot_map).astype(str)
cl_score["auto_annot"] = cl_score.index.map(annot_map)
cl_score.to_csv(f"{OUT}/cluster_mean_scores_annot.csv")
adata.obs[["leiden","celltype_auto"]].to_csv(f"{OUT}/cell_annotation.csv")

# summary counts
summ = adata.obs.groupby(["leiden","celltype_auto"]).size().reset_index(name="n_cells").sort_values("n_cells", ascending=False)
summ.to_csv(f"{OUT}/annotation_summary.csv", index=False)
print("[5] annotation summary:", flush=True)
print(summ.to_string(index=False), flush=True)

# ---- 图 ----
sc.settings.set_figure_params(dpi=120, figsize=(8,6), facecolor="white")
sc.pl.umap(adata, color=["leiden"], legend_loc="on data", show=False, save="-leiden.png")
sc.pl.umap(adata, color=["celltype_auto"], legend_loc="on data", show=False, save="-celltype_auto.png")
# marker dotplot (cluster level, downsample-safe: use mean expr per cluster)
from scipy.stats import zscore
dot_cols = []
for g in present:
    vals = Xd[:, gene_idx[g]]
    if vals.std() < 1e-8:
        continue
    dot_cols.append(g)
# save cluster x marker mean table for external plotting
cm = pd.DataFrame(Xd, columns=present)
cm["leiden"] = adata.obs["leiden"].values
cm.groupby("leiden").mean(numeric_only=True).to_csv(f"{OUT}/cluster_marker_mean.csv")
print("[6] plots + tables saved", flush=True)

with open(f"{OUT}/DONE_SCANVI_CLUSTER.flag", "w") as f:
    f.write("OK\n")
print("SCANVI_CLUSTER_DONE", flush=True)
