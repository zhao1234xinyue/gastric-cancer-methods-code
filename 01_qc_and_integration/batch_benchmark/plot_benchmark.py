# 独立绘图脚本: 根据 benchmark CSV 生成仿 benchmarker.png 格式热图
# 用法: python plot_benchmark.py <csv_path> <out_png> <batch_label>
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def plot_benchmark_heatmap(df, out_path, batch_label):
    # 列名规范化 (KBET -> kBET, 兼容不同大小写)
    rename = {'KBET': 'kBET', 'Kbet': 'kBET', 'kbet': 'kBET'}
    df = df.rename(columns=rename)
    # 确保索引是 method
    if 'method' in df.columns:
        df = df.set_index('method')
    # 数值转换 (非数值列丢弃)
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors='coerce')
    # 指标分组 (按 scib_metrics 顺序)
    batch_metrics = ['PCR comparison', 'Graph connectivity', 'iLISI', 'kBET', 'BRAS']
    bio_metrics = ['Isolated labels', 'KMeans NMI', 'KMeans ARI', 'Silhouette label', 'cLISI']
    agg_metrics = ['Batch correction', 'Bio conservation', 'Total']
    col_order = [c for c in batch_metrics + bio_metrics + agg_metrics if c in df.columns]
    # 按 Total 降序排列方法
    if 'Total' in df.columns:
        df = df.sort_values('Total', ascending=False)
    methods = list(df.index)
    data = df[col_order].values.astype(float)

    fig, ax = plt.subplots(figsize=(12, 0.55 * len(methods) + 2.5), dpi=200)
    im = ax.imshow(data, cmap='viridis', aspect='auto', vmin=0, vmax=1)
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels(col_order, rotation=45, ha='right', fontsize=9)
    ax.set_yticks(range(len(methods)))
    ax.set_yticklabels(methods, fontsize=11)
    ax.tick_params(length=0)

    # 分组分隔线 (batch | bio | agg)
    n1 = len(batch_metrics)
    n2 = n1 + len(bio_metrics)
    for xpos in [n1 - 0.5, n2 - 0.5]:
        ax.axvline(x=xpos, color='white', linewidth=1.8)

    # 格内数值
    for i in range(len(methods)):
        for j in range(len(col_order)):
            v = data[i, j]
            if np.isnan(v):
                continue
            color = 'white' if v < 0.55 else 'black'
            ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=8, color=color)

    # 颜色条
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label('Score', fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    ax.set_title(f'scIB Benchmarker — batch: {batch_label} (7 methods)',
                 fontsize=13, pad=14)
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f'热图已保存: {out_path}')
    print(f'方法数: {len(methods)}, 指标数: {len(col_order)}')
    print('方法排序 (Total 降序):', methods)
    print('Total 分数:', {m: round(float(df.loc[m, "Total"]), 4) for m in methods})

if __name__ == '__main__':
    csv_path = sys.argv[1] if len(sys.argv) > 1 else r'C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20\benchmark_partial_Datasers_type.csv'
    out_path = sys.argv[2] if len(sys.argv) > 2 else r'C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20\benchmark_heatmap_Datasers_type.png'
    batch_label = sys.argv[3] if len(sys.argv) > 3 else 'Datasers_type'
    df = pd.read_csv(csv_path)
    plot_benchmark_heatmap(df, out_path, batch_label)
