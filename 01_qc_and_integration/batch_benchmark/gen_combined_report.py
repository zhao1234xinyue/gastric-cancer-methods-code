# 综合评估: 合并 Datasers_type + orig.ident 两个批次键的评估结果
# 输出: 综合对比表 + 双批次热图 + 综合排名
import sys, os, base64
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

D = r"C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20"
DT_CSV = os.path.join(D, "benchmark_partial_Datasers_type.csv")
OI_CSV = os.path.join(D, "benchmark_partial_orig.ident.csv")

METHOD_GROUPS = {
    'Deep generative': ['scVI', 'scANVI'],
    'Linear (embedding)': ['Harmony', 'RPCA', 'FastMNN'],
    'Graph-based': ['BBKNN'],
    'Baseline': ['Uncorrected'],
}
GROUP_COLORS = {'Deep generative': '#1D9E75', 'Linear (embedding)': '#378ADD',
                'Graph-based': '#D4537E', 'Baseline': '#888780'}
G_MAP = {m: g for g, ms in METHOD_GROUPS.items() for m in ms}

def load(csv):
    if not os.path.exists(csv):
        return None
    df = pd.read_csv(csv).set_index('method')
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    return df

def heatmap(df, col_order, out_path, title, batch_metrics_n=5):
    df = df.sort_values('Total', ascending=False)
    methods = list(df.index)
    data = df[col_order].values.astype(float)
    n_m, n_c = len(methods), len(col_order)
    cell_w, cell_h = 0.42, 0.42
    fig_w = 1.55 + n_c * cell_w + 0.6
    fig_h = 1.05 + n_m * cell_h + 1.15
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=200)
    im = ax.imshow(data, cmap='viridis', aspect='auto', vmin=0, vmax=1, interpolation='nearest')
    ax.set_xticks(range(n_c))
    ax.set_xticklabels(col_order, rotation=45, ha='right', fontsize=7)
    ax.set_yticks(range(n_m))
    ax.set_yticklabels(methods, fontsize=8)
    ax.tick_params(length=0)
    for xpos in [batch_metrics_n - 0.5, batch_metrics_n + 5 - 0.5]:
        ax.axvline(x=xpos, color='white', linewidth=2.0)
    for i in range(n_m):
        for j in range(n_c):
            v = data[i, j]
            if np.isnan(v): continue
            color = 'white' if v < 0.55 else 'black'
            ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=6.5, color=color)
    # 左侧分组色条
    x0, y0, w, h = ax.get_position().x0, ax.get_position().y0, ax.get_position().width, ax.get_position().height
    axg = fig.add_axes([x0 - 0.028, y0, 0.018, h])
    axg.set_xlim(0, 1); axg.set_ylim(-0.5, n_m - 0.5); axg.axis('off')
    for i, m in enumerate(methods):
        g = G_MAP.get(m, 'Baseline')
        axg.add_patch(Rectangle((0, i - 0.46), 1, 0.92, facecolor=GROUP_COLORS[g], edgecolor='none'))
    axg.invert_yaxis()
    cbar = fig.colorbar(im, ax=ax, fraction=0.028, pad=0.02)
    cbar.set_label('Score', fontsize=7); cbar.ax.tick_params(labelsize=6)
    ax.set_title(title, fontsize=10, pad=8)
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor='none', label=g)
               for g, c in GROUP_COLORS.items() if any(G_MAP.get(m) == g for m in methods)]
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.06),
              ncol=len(handles), frameon=False, fontsize=6.5)
    fig.savefig(out_path, bbox_inches='tight', facecolor='white', dpi=200)
    plt.close(fig)
    print(f'热图已保存: {out_path}')

def main():
    dt = load(DT_CSV)
    oi = load(OI_CSV)
    col_order = ['PCR comparison', 'Graph connectivity', 'iLISI', 'kBET', 'BRAS',
                 'Isolated labels', 'KMeans NMI', 'KMeans ARI', 'Silhouette label', 'cLISI',
                 'Batch correction', 'Bio conservation', 'Total']
    col_order = [c for c in col_order if dt is not None and c in dt.columns]

    if dt is not None:
        heatmap(dt, col_order, os.path.join(D, "benchmark_heatmap_Datasers_type_v3.png"),
                'scIB Benchmarker - batch: Datasers_type (2 platform)')
    if oi is not None:
        heatmap(oi, col_order, os.path.join(D, "benchmark_heatmap_orig.ident_v3.png"),
                'scIB Benchmarker - batch: orig.ident (151 samples)')
    else:
        print("提示: orig.ident CSV 尚未生成 (配额限制), 仅输出 Datasers_type 热图")

    # 综合对比表
    if dt is not None and oi is not None:
        methods = sorted(set(dt.index) & set(oi.index))
        rows = []
        for m in methods:
            d, o = dt.loc[m], oi.loc[m]
            rows.append({
                'method': m, 'group': G_MAP.get(m, '-'),
                'dt_Total': d['Total'], 'oi_Total': o['Total'],
                'combo_Total': (d['Total'] + o['Total']) / 2,
                'dt_Batch': d['Batch correction'], 'oi_Batch': o['Batch correction'],
                'dt_Bio': d['Bio conservation'], 'oi_Bio': o['Bio conservation'],
            })
        combo = pd.DataFrame(rows).sort_values('combo_Total', ascending=False)
        combo.to_csv(os.path.join(D, "benchmark_combined_summary.csv"), index=False)
        print("\n=== 综合排名 (两个批次键平均) ===")
        print(combo[['method', 'group', 'dt_Total', 'oi_Total', 'combo_Total']].to_string())
    else:
        print("\n综合对比需两个 batch 键结果, orig.ident 完成后重跑本脚本")

if __name__ == '__main__':
    main()
