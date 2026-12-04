# 绘图脚本 v3: 干净紧凑热图 (修复文字偏移/方块过大/标签重叠)
# - 紧凑格子: 每格 0.42 英寸
# - 格内数值严格居中 (ha/va center, 小字号)
# - 列标签 45° 旋转 + 底部留白, 行标签紧凑
# - 保留: viridis + 指标分组分隔线 + 左侧方法分组色条 + 底部图例
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

METHOD_GROUPS = {
    'Deep generative': ['scVI', 'scANVI'],
    'Linear (embedding)': ['Harmony', 'RPCA', 'FastMNN'],
    'Graph-based': ['BBKNN'],
    'Baseline': ['Uncorrected'],
}
GROUP_COLORS = {
    'Deep generative': '#1D9E75',
    'Linear (embedding)': '#378ADD',
    'Graph-based': '#D4537E',
    'Baseline': '#888780',
}
METHOD_GROUP_MAP = {}
for g, ms in METHOD_GROUPS.items():
    for m in ms:
        METHOD_GROUP_MAP[m] = g

def plot_benchmark_heatmap(df, out_path, batch_label):
    df = df.rename(columns={'KBET': 'kBET', 'Kbet': 'kBET', 'kbet': 'kBET'})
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

    n_m, n_c = len(methods), len(col_order)
    cell_w, cell_h = 0.42, 0.42          # 紧凑格子
    row_label_w, col_label_h = 1.55, 1.05  # 边距
    fig_w = row_label_w + n_c * cell_w + 0.6
    fig_h = col_label_h + n_m * cell_h + 1.15

    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=200)

    im = ax.imshow(data, cmap='viridis', aspect='auto', vmin=0, vmax=1,
                   interpolation='nearest')
    ax.set_xticks(range(n_c))
    ax.set_xticklabels(col_order, rotation=45, ha='right', fontsize=7)
    ax.set_yticks(range(n_m))
    ax.set_yticklabels(methods, fontsize=8)
    ax.tick_params(length=0)

    # 分组分隔线
    n1, n2 = len(batch_metrics), len(batch_metrics) + len(bio_metrics)
    for xpos in [n1 - 0.5, n2 - 0.5]:
        ax.axvline(x=xpos, color='white', linewidth=2.0)

    # 格内数值: 严格居中
    for i in range(n_m):
        for j in range(n_c):
            v = data[i, j]
            if np.isnan(v):
                continue
            color = 'white' if v < 0.55 else 'black'
            ax.text(j, i, f'{v:.2f}', ha='center', va='center',
                    fontsize=6.5, color=color, linespacing=1.0)

    # 左侧方法分组色条 (窄)
    axg = ax.inset_axes([-0.045, 0, 0.03, 1]) if False else None
    # 用 twin/offset 方式: 在左侧加色条
    x0, y0, w, h = ax.get_position().x0, ax.get_position().y0, ax.get_position().width, ax.get_position().height
    ax_grp = fig.add_axes([x0 - 0.028, y0, 0.018, h])
    ax_grp.set_xlim(0, 1); ax_grp.set_ylim(-0.5, n_m - 0.5)
    ax_grp.axis('off')
    for i, m in enumerate(methods):
        g = METHOD_GROUP_MAP.get(m, 'Baseline')
        ax_grp.add_patch(Rectangle((0, i - 0.46), 1, 0.92,
                                   facecolor=GROUP_COLORS[g], edgecolor='none'))
    ax_grp.invert_yaxis()

    # 颜色条 (右侧)
    cbar = fig.colorbar(im, ax=ax, fraction=0.028, pad=0.02)
    cbar.set_label('Score', fontsize=7)
    cbar.ax.tick_params(labelsize=6)

    # 标题
    ax.set_title(f'scIB Benchmarker - batch: {batch_label} ({n_m} methods)',
                 fontsize=10, pad=8)

    # 底部图例
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c, edgecolor='none', label=g)
               for g, c in GROUP_COLORS.items()
               if any(METHOD_GROUP_MAP.get(m) == g for m in methods)]
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.06),
              ncol=len(handles), frameon=False, fontsize=6.5)

    fig.savefig(out_path, bbox_inches='tight', facecolor='white', dpi=200)
    plt.close(fig)
    print(f'热图已保存: {out_path} ({fig_w:.1f}x{fig_h:.1f} in)')
    print('方法排序:', methods)

if __name__ == '__main__':
    csv_path = sys.argv[1] if len(sys.argv) > 1 else r'C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20\benchmark_partial_Datasers_type.csv'
    out_path = sys.argv[2] if len(sys.argv) > 2 else r'C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20\benchmark_heatmap_Datasers_type_v3.png'
    batch_label = sys.argv[3] if len(sys.argv) > 3 else 'Datasers_type'
    df = pd.read_csv(csv_path)
    plot_benchmark_heatmap(df, out_path, batch_label)
