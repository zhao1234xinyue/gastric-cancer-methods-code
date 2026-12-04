# 生成 scIB 评估完整报告 HTML
import base64, os
import pandas as pd
import numpy as np

D = r"C:\Users\赵玉森\WorkBuddy\2026-08-10-13-38-20"
CSV = os.path.join(D, "benchmark_partial_Datasers_type.csv")
IMG = os.path.join(D, "benchmark_heatmap_Datasers_type_v2.png")
OUT = os.path.join(D, "scIB_批次校正方法评估报告.html")

df = pd.read_csv(CSV)
df = df.set_index('method')
for c in df.columns:
    df[c] = pd.to_numeric(df[c], errors='coerce')

# Total 排序
df = df.sort_values('Total', ascending=False)

# 图片 base64
with open(IMG, "rb") as f:
    img_b64 = "data:image/png;base64," + base64.b64encode(f.read()).decode()

# 方法分组
groups = {
    'Deep generative': ['scVI', 'scANVI'],
    'Linear (embedding)': ['Harmony', 'RPCA', 'FastMNN'],
    'Graph-based': ['BBKNN'],
    'Baseline': ['Uncorrected'],
}
gmap = {}
for g, ms in groups.items():
    for m in ms:
        gmap[m] = g

# 指标说明
metric_desc = {
    'PCR comparison': '批次效应主成分回归（高=好）',
    'Graph connectivity': '图连通性（高=好）',
    'iLISI': '局部逆辛普森指数-批次（高=好）',
    'kBET': '批次平衡检验（高=好）',
    'BRAS': '批次去除得分（高=好）',
    'Isolated labels': '孤立标签 ASW（高=好）',
    'KMeans NMI': '聚类 NMI（高=好）',
    'KMeans ARI': '聚类 ARI（高=好）',
    'Silhouette label': '标签轮廓系数（高=好）',
    'cLISI': '局部逆辛普森指数-细胞类型（高=好）',
    'Batch correction': '批次校正聚合分（0.4×batch指标）',
    'Bio conservation': '生物学保持聚合分（0.6×bio指标）',
    'Total': '综合分 = 0.4×batch + 0.6×bio',
}

# 表格行
rows = ""
for m in df.index:
    g = gmap.get(m, '-')
    cls = {'Deep generative': 'up', 'Linear (embedding)': 'mid',
           'Graph-based': 'down', 'Baseline': 'base'}.get(g, '')
    row = f"<tr><td><strong>{m}</strong><br><span class='small'>{g}</span></td>"
    for c in df.columns:
        v = df.loc[m, c]
        row += f"<td>{v:.3f}</td>" if not np.isnan(v) else "<td>–</td>"
    row += "</tr>"
    rows += row

# 指标表头
headers = "".join(f"<th title='{metric_desc.get(c, '')}'>{c}</th>" for c in df.columns)

# 解读要点
top1 = df.index[0]
top2 = df.index[1]

html = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>单细胞批次校正方法 scIB 评估报告</title>
<style>
:root {{ --primary:#1a5276; --bg:#f8f9fa; --card:#fff; --border:#dee2e6; --text:#212529; --muted:#6c757d; }}
* {{ box-sizing:border-box; margin:0; padding:0; }}
body {{ font-family:"Segoe UI","Microsoft YaHei",sans-serif; background:var(--bg); color:var(--text); line-height:1.7; }}
.container {{ max-width:1200px; margin:0 auto; padding:30px 20px; }}
header {{ background:linear-gradient(135deg,#1a5276,#2471a3); color:#fff; padding:40px 20px; text-align:center; }}
header h1 {{ font-size:1.8em; margin-bottom:8px; }}
header p {{ opacity:.9; }}
.card {{ background:var(--card); border:1px solid var(--border); border-radius:8px; padding:24px 28px; margin:22px 0; box-shadow:0 1px 3px rgba(0,0,0,.06); }}
h2 {{ color:var(--primary); border-bottom:3px solid var(--primary); padding-bottom:8px; margin-bottom:16px; font-size:1.3em; }}
h3 {{ color:var(--primary); margin:16px 0 8px; }}
table {{ width:100%; border-collapse:collapse; font-size:.82em; margin:10px 0; }}
th {{ background:#eaf2f8; color:var(--primary); padding:7px 6px; text-align:left; border:1px solid var(--border); }}
td {{ padding:6px 6px; border:1px solid var(--border); text-align:center; }}
tr:nth-child(even) {{ background:#fafbfc; }}
.up {{ color:#1e8449; font-weight:600; }}
.mid {{ color:#185fa5; font-weight:600; }}
.down {{ color:#c0392b; font-weight:600; }}
.base {{ color:#6c757d; font-weight:600; }}
figure {{ margin:20px 0; text-align:center; }}
figure img {{ max-width:100%; border:1px solid var(--border); border-radius:6px; }}
figcaption {{ font-size:.85em; color:var(--muted); margin-top:8px; }}
.note {{ background:#fef9e7; border-left:4px solid #b9770e; padding:12px 16px; margin:12px 0; border-radius:4px; font-size:.92em; }}
.info {{ background:#eef4fb; border-left:4px solid var(--primary); padding:12px 16px; margin:12px 0; border-radius:4px; font-size:.92em; }}
.small {{ font-size:.8em; color:var(--muted); }}
.rank-card {{ display:flex; gap:14px; flex-wrap:wrap; margin:16px 0; }}
.rank-item {{ flex:1; min-width:150px; background:#f4f8fb; border:1px solid var(--border); border-radius:8px; padding:14px 16px; text-align:center; }}
.rank-item .r {{ font-size:1.6em; font-weight:700; color:var(--primary); }}
.rank-item .m {{ font-size:1em; font-weight:600; margin-top:4px; }}
.rank-item .s {{ font-size:.85em; color:var(--muted); }}
footer {{ text-align:center; color:var(--muted); padding:30px; font-size:.85em; }}
</style>
</head>
<body>
<header>
  <h1>单细胞批次校正方法 scIB 评估报告</h1>
  <p>357,314 cells × 4,000 HVGs · 7 种整合方法 · scib_metrics Benchmarker</p>
  <p class="small" style="color:#d6eaf8">批次键：Datasers_type（2 平台类）· 生成时间 2026-08-24</p>
</header>
<div class="container">

<div class="card">
  <h2>📌 结果摘要</h2>
  <p>对 7 种批次校正方法（Uncorrected 基线、Harmony、BBKNN、scVI、scANVI、Seurat RPCA、FastMNN）在 357,314 个细胞的整合数据上，使用 <b>scib_metrics Benchmarker</b> 计算 10 项指标（5 项批次校正 + 5 项生物学保持），综合分为 <b>0.4×批次校正 + 0.6×生物学保持</b>。</p>
  <div class="rank-card">
    <div class="rank-item"><div class="r">🥇</div><div class="m">{top1}</div><div class="s">Total {df.loc[top1,'Total']:.3f}</div></div>
    <div class="rank-item"><div class="r">🥈</div><div class="m">{top2}</div><div class="s">Total {df.loc[top2,'Total']:.3f}</div></div>
    <div class="rank-item"><div class="r">🥉</div><div class="m">{df.index[2]}</div><div class="s">Total {df.loc[df.index[2],'Total']:.3f}</div></div>
  </div>
  <p><b>核心结论</b>：深度生成模型 <b>{top1}</b>（{df.loc[top1,'Total']:.3f}）与 <b>{top2}</b>（{df.loc[top2,'Total']:.3f}）综合表现最优，显著优于其余方法；R 端 <b>FastMNN</b> 第三（{df.loc['FastMNN','Total']:.3f}）。</p>
</div>

<div class="card">
  <h2>🔬 方法学</h2>
  <h3>7 种评估方法</h3>
  <table>
    <tr><th>类别</th><th>方法</th><th>说明</th></tr>
    <tr><td style="color:#1D9E75;font-weight:600">Deep generative</td><td>scVI / scANVI</td><td>深度生成模型（负二项变分自编码），scANVI 为半监督版本</td></tr>
    <tr><td style="color:#378ADD;font-weight:600">Linear (embedding)</td><td>Harmony / RPCA / FastMNN</td><td>线性/矩阵分解类：Harmony（软聚类迭代）、Seurat RPCA（锚点整合）、FastMNN（MNN 校正）</td></tr>
    <tr><td style="color:#D4537E;font-weight:600">Graph-based</td><td>BBKNN</td><td>基于批次感知 kNN 图的图方法</td></tr>
    <tr><td style="color:#888780;font-weight:600">Baseline</td><td>Uncorrected</td><td>未校正基线（标准预处理 + PCA）</td></tr>
  </table>
  <h3>指标体系</h3>
  <ul>
    <li><b>批次校正（5 项）</b>：PCR comparison、Graph connectivity、iLISI、kBET、BRAS</li>
    <li><b>生物学保持（5 项）</b>：Isolated labels、KMeans NMI、KMeans ARI、Silhouette label、cLISI</li>
    <li><b>综合分</b>：Batch correction（5 项批次指标均值）+ Bio conservation（5 项生物指标均值）+ Total = 0.4×batch + 0.6×bio</li>
  </ul>
</div>

<div class="card">
  <h2>📊 完整结果表（按 Total 排序）</h2>
  <table>
    <tr><th>方法</th>{headers}</tr>
    {rows}
  </table>
  <p class="small">格内数值为各指标得分（0-1，越高越好）；鼠标悬停表头查看指标说明。</p>
</div>

<div class="card">
  <h2>🖼 热图（仿 Benchmarker 标准格式）</h2>
  <figure>
    <img src="{img_b64}" alt="scIB benchmark heatmap">
    <figcaption><b>图 1</b> 7 方法 × 13 指标热图。左侧色条为方法类别（绿=深度生成、蓝=线性、粉=图方法、灰=基线）；顶部色块为指标分组（Batch correction / Bio conservation / Aggregate）；viridis 配色，格内数值。</figcaption>
  </figure>
</div>

<div class="card">
  <h2>🧬 结果解读</h2>
  <h3>1. 深度生成模型全面领先</h3>
  <p><b>{top1}</b>（Total {df.loc[top1,'Total']:.3f}）与 <b>{top2}</b>（{df.loc[top2,'Total']:.3f}）包揽前二。两者在生物学保持（Bio conservation {df.loc[top1,'Bio conservation']:.3f} / {df.loc[top2,'Bio conservation']:.3f}）上明显优于其他方法，同时批次校正分数（{df.loc[top1,'Batch correction']:.3f} / {df.loc[top2,'Batch correction']:.3f}）也最高——说明生成模型在去批次的同时最大程度保留了细胞类型结构。</p>
  <h3>2. PCR 指标的显著差异</h3>
  <p>scVI（0.{df.loc['scVI','PCR comparison']:.1f} 级）与 scANVI 的 PCR comparison 接近 1，远超其他方法——深度生成模型的潜在空间与批次相关性最低，去批次最彻底。</p>
  <h3>3. R 方法对比</h3>
  <p><b>FastMNN</b>（{df.loc['FastMNN','Total']:.3f}）优于 <b>Harmony</b>（{df.loc['Harmony','Total']:.3f}）；<b>RPCA</b>（{df.loc['RPCA','Total']:.3f}）排名垫底，其 Graph connectivity 仅 {df.loc['RPCA','Graph connectivity']:.3f}——RPCA 整合后图结构破碎，可能与其锚点整合策略在大规模异质数据上的局限性有关。</p>
  <h3>4. 基线未被超越的方法</h3>
  <p>Uncorrected（{df.loc['Uncorrected','Total']:.3f}）与 BBKNN（{df.loc['BBKNN','Total']:.3f}）得分接近——BBKNN 在此数据集上未见显著提升，提示图谱类方法对 2 平台批次场景的增益有限。</p>
</div>

<div class="card">
  <h2>⚠️ 说明与局限</h2>
  <div class="note">
    <p><b>iLISI 多数为 0</b>：在 Datasers_type（仅 2 个平台类）的批次设定下，iLISI 区分度极低，主要参考其余指标。</p>
    <p><b>批次键选择</b>：本报告采用 <b>Datasers_type（scRNA_seq / snRNA-seq 2 平台类）</b>。样本级批次（orig.ident，151 类）的完整评估因<b>集群配额限制</b>（用户 QOS 核分钟配额约 20160/周期，Datasers_type 评估已消耗大部分）暂未完成；待配额重置后可续跑（脚本已支持断点续跑，自动跳过已完成方法），届时补充第二张热图与对比。</p>
  </div>
  <div class="info">
    <p>分析框架：scib_metrics 0.5.6 Benchmarker · 细胞数 357,314 · 基因 4,000 HVG（seurat_v3）· 无 Scanorama（未完成，已按约定排除）</p>
  </div>
</div>

<footer>WorkBuddy · 单细胞批次校正评估 · 2026-08-24</footer>
</div>
</body>
</html>
"""

with open(OUT, "w", encoding="utf-8") as f:
    f.write(html)
print(f"报告已生成: {OUT} ({os.path.getsize(OUT)//1024} KB)")
