# 绘图脚本 v2: 仿桌面 benchmarker.png 风格
# - 宽扁布局, 方法(行) x 指标(列) 网格
# - 左侧方法分组色条 (按方法类别着色)
# - 顶部指标分组标签 (batch/bio/agg)
# - viridis 配色 + 格内数值 + 按 Total 排序
# 用法: python plot_benchmark_v2.py <csv_path> <out_png> <batch_label>
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# 方法类别分组 (左侧色条)
METHOD_GROUPS = {
    'Deep generative': ['scVI', 'scANVI'],
    'Linear (embedding)': ['Harmony', 'RPCA', 'FastMNN'],
    'Graph-based': ['BBKNN'],
    'Baseline': ['Uncorrected'],
}
GROUP_COLORS = {
    'Deep generative': '#1D9E75',   # 绿
    'Linear (embedding)': '#378ADD', # 蓝
    'Graph-based': '#D4537E',        # 粉
    'Baseline': '#888780',           # 灰
}
METHOD_GROUP_MAP = {}
for g, ms in METHOD_GROUPS.items():
    for m in ms:
        METHOD_GROUP_MAP[m] = g

def plot_benchmark_heatmap(df, out_path, batch_label):
    rename = {'KBET': 'kBET', 'Kbet': 'kBET', 'kbet': 'kBET'}
    df = df.rename(columns=rename)
    if 'method' in df.columns:
        df = df.set_index('method')
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors='coerce')

    batch_metrics = ['PCR comparison', 'Graph connectivity', 'iLISI', 'kBET', 'BRAS']
    bio_metrics = ['Isolated labels', 'KMeans NMI', 'KMeans ARI', 'Silhouette label', 'cLISI']
    agg_metrics = ['Batch correction', 'Bio conservation', 'Total']
    col_order = [c for c in batch_metrics + bio_metrics + agg_metrics if c in df.columns]

    if 'Total' in df.columns:
        df = df.sort_values('Total', ascending=False)
    methods = list(df.index)
    data = df[col_order].values.astype(float)

    n_methods = len(methods)
    n_metrics = len(col_order)

    # 宽扁布局: 格宽 0.62, 格高 0.5
    fig_w = 3.0 + n_metrics * 0.62
    fig_h = 2.2 + n_methods * 0.5
    fig = plt.figure(figsize=(fig_w, fig_h), dpi=200)

    # [左侧色条 | 热图 | 颜色条]
    ax_cbar = fig.add_axes([0.905, 0.16, 0.025, 0.68])
    ax_hm = fig.add_axes([0.155, 0.16, 0.74, 0.68])
    ax_grp = fig.add_axes([0.100, 0.16, 0.045, 0.68])

    # ---- 热图 ----
    im = ax_hm.imshow(data, cmap='viridis', aspect='auto', vmin=0, vmax=1)
    ax_hm.set_xticks(range(n_metrics))
    ax_hm.set_xticklabels(col_order, rotation=45, ha='right', fontsize=9)
    ax_hm.set_yticks(range(n_methods))
    ax_hm.set_yticklabels(methods, fontsize=10)
    ax_hm.tick_params(length=0)
    for spine in ax_hm.spines.values():
        spine.set_visible(False)

    # 指标分组分隔线
    n1 = len(batch_metrics); n2 = n1 + len(bio_metrics)
    for xpos in [n1 - 0.5, n2 - 0.5]:
        ax_hm.axvline(x=xpos, color='white', linewidth=2.0)

    # 格内数值
    for i in range(n_methods):
        for j in range(n_metrics):
            v = data[i, j]
            if np.isnan(v):
                continue
            color = 'white' if v < 0.55 else 'black'
            ax_hm.text(j, i, f'{v:.2f}', ha='center', va='center',
                       fontsize=8, color=color)

    # ---- 顶部指标分组标签 ----
    ax_top = fig.add_axes([0.155, 0.86, 0.74, 0.10])
    ax_top.set_xlim(0, n_metrics); ax_top.set_ylim(0, 1)
    ax_top.axis('off')
    groups_top = [
        ('Batch correction', 0, n1, '#E6F1FB'),
        ('Bio conservation', n1, n2, '#E1F5EE'),
        ('Aggregate', n2, n_metrics, '#FAEEDA'),
    ]
    for gname, g0, g1, gc in groups_top:
        ax_top.add_patch(Rectangle((g0, 0.25), g1 - g0, 0.5, facecolor=gc,
                                   edgecolor='none'))
        ax_top.text((g0 + g1) / 2, 0.5, gname, ha='center', va='center',
                    fontsize=9, fontweight='bold')

    # ---- 左侧方法分组色条 ----
    ax_grp.set_xlim(0, 1); ax_grp.set_ylim(-0.5, n_methods - 0.5)
    ax_grp.axis('off')
    for i, m in enumerate(methods):
        g = METHOD_GROUP_MAP.get(m, 'Baseline')
        ax_grp.add_patch(Rectangle((0, i - 0.42), 1, 0.84,
                                   facecolor=GROUP_COLORS[g], edgecolor='none'))

    # ---- 图例 (方法分组) ----
    handles = [plt.Line2D([0], [0], marker='s', color='w', markerfacecolor=c,
                          markersize=11, label=g)
               for g, c in GROUP_COLORS.items() if any(METHOD_GROUP_MAP.get(m) == g for m in methods)]
    ax_legend = fig.add_axes([0.155, 0.935, 0.74, 0.05])
    ax_legend.axis('off')
    ax_legend.legend(handles=handles, loc='center', ncol=len(handles),
                     frameon=False, fontsize=8)

    # ---- 颜色条 ----
    cbar = fig.colorbar(im, cax=ax_cbar)
    cbar.set_label('Score', fontsize=8)
    cbar.ax.tick_params(labelsize=7)

    # 标题
    fig.suptitle(f'scIB Benchmarker — batch: {batch_label} ({n_methods} methods)',
                 fontsize=12, y=0.98)

    fig.savefig(out_path, facecolor='white')
    plt.close(fig)
    print(f'热图已保存: {out_path}')
    print(f'方法数: {n_methods}, 指标数: {n_metrics}')
    print('方法排序 (Total 降序):', methods)
    print('Total:', {m: round(float(df.loc[m, "Total"]), 4) for m in methods})

if __name__ == '__main__':
    csv_path = sys.argv[1] if len(sys.argv) > 1 else r'C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20\benchmark_partial_Datasers_type.csv'
    out_path = sys.argv[2] if len(sys.argv) > 2 else r'C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20\benchmark_heatmap_Datasers_type_v2.png'
    batch_label = sys.argv[3] if len(sys.argv) > 3 else 'Datasers_type'
    df = pd.read_csv(csv_path)
    plot_benchmark_heatmap(df, out_path, batch_label)
