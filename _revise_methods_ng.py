import copy
import re
import shutil
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_参考NG方法修改.docx')
WORK_COPY = Path(r'C:\Users\赵玉森\WorkBuddy\2026-11-25-09-12-19\胃癌多组学_Methods_中文版_参考NG方法修改.docx')

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
XML = 'http://www.w3.org/XML/1998/namespace'
ns = '{' + W + '}'
CITE_RE = re.compile(r'(\[\d+\])')

REVISED = {
2: '1. 数据来源、样本处理与质量控制',
3: (
    '本研究纳入 scRNA-seq 与 snRNA-seq 两套单细胞转录组数据。scRNA-seq 数据来自六个公开 GEO 数据集'
    '（GSE134520、GSE150290、GSE163558、GSE167297、GSE183904 与 GSE201347），共 134 例样本，其中癌旁黏膜 45 例、'
    '浅表性胃炎（SG）6 例、慢性萎缩性胃炎（CAG）3 例、肠上皮化生（IM）8 例、早期胃癌（EGC）23 例和进展期胃癌（AGC）49 例。'
    'snRNA-seq 数据为本研究自行采集，共 18 例样本，其中正常胃黏膜（Normal）3 例、SG 2 例、CAG 3 例、IM 4 例、EGC 3 例和 AGC 3 例。'
    '两套数据分别进行质量控制。首先按样本采用 scDblFinder[1] 检测并去除双细胞，共识别 17,889 个双细胞（6.69%）；'
    '由于 scDblFinder 对单核数据的判别效能有限，snRNA-seq 进一步结合谱系标志基因共表达进行辅助判定。'
    '随后按样本采用 DecontX（celda 1.26.0）[2] 估计背景表达谱和污染率，并校正环境 RNA 污染。'
    '最后去除线粒体基因比例 >25%、血红蛋白基因比例 >5%、nFeature_RNA <200 或 >8,000 的细胞，'
    '最终获得 357,314 个高质量细胞，用于批次效应基准评估、数据整合和下游分析。'
),
4: '2. 批次效应基准评估与整合表征选择',
5: (
    '在 357,314 个质控后细胞中，对跨平台 scRNA-seq 与 snRNA-seq 数据的整合策略进行基准评估。'
    '标准化、高变基因筛选和主成分分析（PCA）均使用 Scanpy 1.10.3[3] 完成；按样本来源筛选 4,000 个高变基因后进行 PCA。'
    '比较方法包括未校正基线、Harmony[4]、BBKNN[5]、scVI[6]、scANVI[7]、Seurat RPCA[8] 与 FastMNN[9]。'
    'Harmony 将测序平台和样本作为批次协变量并作用于 PCA 空间；BBKNN 构建跨批次邻域图；'
    'scVI 和 scANVI 基于 scvi-tools 实现，并采用联合批次键，其中 scVI 的潜在空间为 30 维，最多训练 150 轮。'
),
6: (
    '整合效果使用 scib_metrics 0.5.6[10] 的 Benchmarker 模块评价。批次校正指标包括 PCR comparison、graph connectivity、'
    'iLISI、kBET 和 BRAS；生物学信息保持指标包括 isolated labels、KMeans NMI、KMeans ARI、silhouette label 和 cLISI。'
    '按照 scIB 框架[10]，综合得分为 0.4 × 批次校正得分 + 0.6 × 生物学信息保持得分。'
    'scANVI 综合得分最高（0.5868），其后依次为 scVI（0.5547）、FastMNN（0.4939）、Harmony（0.4487）、'
    'BBKNN 与未校正基线（均为 0.4342）和 RPCA（0.3886）。因此选用 30 维 scANVI 潜在空间作为下游整合表征。'
),
7: '3. 整合后细胞聚类、注释与组成分析',
8: (
    '以 30 维 scANVI 潜在表征作为全部 357,314 个细胞的输入，构建含 15 个邻居的 k 近邻图，'
    '经 UMAP[11] 降维后，采用 Leiden[12] 聚类（分辨率 0.6），得到 26 个细胞簇。'
),
9: (
    '细胞类型依据经典标志基因进行人工注释。基于对数归一化矩阵，计算 14 类主要细胞群标志基因的逐基因 z-score；'
    '将各细胞类型内的得分取平均后，把每个细胞簇归入平均得分最高的类型。标志基因组合如下：'
    '颈黏液细胞（MUC6、TFF2）、表面黏液细胞（GKN1、TFF1、MUC5AC）、肠内分泌细胞（CHGA、CHGB、SCG2、SCG5）、'
    '增殖细胞（MKI67、STMN1、TOP2A）、癌细胞（KRT17、OLFM4、CEACAM5）、T 细胞（CD3D、CD2、CD3E）、'
    'B 细胞（MS4A1、CD79A、CD74、HLA-DRA）、浆细胞（JCHAIN、MZB1、SDC1）、NK 细胞（GNLY、NKG7、KLRD1、GZMB）、'
    '巨噬细胞（CD68、CD163、MRC1、CSF1R、C1QA、C1QB、C1QC、APOE）、成纤维细胞（COL1A1、COL1A2、COL3A1、DCN、LUM、VIM）、'
    '平滑肌细胞（MYH11、ACTA2、TAGLN、CNN1、MYL9、PLN、DES、ACTG2、TPM2、CALD1）、'
    '内皮细胞（PECAM1、CDH5、CLDN5、VWF、ENG、PLVAP、RAMP2、EGFL7、EMCN）和肥大细胞（TPSAB1、CPA3、MS4A2、GATA2）。'
),
10: (
    '细胞组成分析以样本（患者）而非单个细胞为统计推断单位，亚型丰度定义为某亚型细胞占该样本全部细胞的比例。'
    '疾病分期按 Normal、SG、CAG、IM、EGC 和 AGC 排列，并在每一亚型内进行分期两两比较。'
    '每一分期对采用两项互补检验：置换检验以两组均值之差的绝对值为统计量，在随机种子 42 下置换标签 999 次，'
    '经验 P 值按（1 + 统计量不小于观测值的置换次数）/1,000 计算；Fisher 精确检验基于检出（比例 >0）与未检出的 2 × 2 列联表，'
    'P 值由 Monte Carlo 模拟估计（B = 2,000）。取两项检验中较小 P 值作为原始 P 值，'
    '并在每一亚型内对所有分期对进行 Benjamini–Hochberg 校正[13]，以 q < 0.05 为显著。'
    '跨平台比较采用 Wilcoxon 秩和检验[14]，并同样进行 Benjamini–Hochberg 校正。'
),
12: (
    '为识别体细胞拷贝数变异，分别对 scRNA-seq 和 snRNA-seq 上皮细胞运行 inferCNV[15]（v1.14.2）。'
    'scRNA-seq 以非上皮细胞为参考，包括 T/NK、B、髓系、肥大细胞等免疫细胞及基质细胞；'
    'snRNA-seq 以 Normal 期四类正常上皮亚型（Chief_Classic、Parietal、Mucous_Neck 和 EEC）为参考。'
    '观测细胞取自 SG、CAG、IM、EGC 和 AGC 期上皮细胞，并按亚型与分期分层抽样。'
    '以计数矩阵、细胞注释文件和基因排序文件作为输入，表达截断值设为 0.1，并启用去噪。'
    'inferCNV 结果仅作为转录组层面判定恶性或癌前上皮的辅助证据，不单独用于定性。'
),
14: (
    '为评价上皮细胞分化状态，分别对 scRNA-seq 与 snRNA-seq 上皮细胞进行 CytoTRACE2[16] 分析。'
    'scRNA-seq 涵盖 SG、CAG、IM、EGC 和 AGC，snRNA-seq 涵盖 Normal、SG、CAG、IM、EGC 和 AGC。'
    '采用 R 版 CytoTRACE2 和人类模型，以原始计数为输入计算细胞得分，并将该得分作为干性与分化潜能的度量。'
    '用于可视化时，对表达矩阵作对数归一化，筛选 2,000 个高变基因，进行 30 个主成分的 PCA 后进行 UMAP 降维。'
    '上皮亚型之间及疾病分期之间的差异采用 Kruskal–Wallis 检验；在每一亚型内，相邻疾病阶段采用 Wilcoxon 秩和检验。'
),
16: (
    'Monocle2[17] 分析在 R 4.2.2 中基于 monocle 2.36.9213 完成。按分期分别由计数数据构建 CellDataSet，'
    '估计大小因子和离散度，并按基因检出情况过滤；降维采用 DDRTree，以 CytoTRACE2 得分最高的 Stem cells 群体作为根节点进行细胞排序。'
),
17: (
    '轨迹相关基因通过 differentialGeneTest 在拟时间的自然样条模型下识别，阈值为 qval < 0.01。'
    '为刻画动态变化，将拟时间划分为 20 个区间，计算各区间平均表达量并进行逐基因 z-score 转换；'
    '趋势方向按 Spearman rho 判定，rho > 0.3 为上升，rho < −0.3 为下降，其余为瞬时。'
    '基因按相关距离进行 Ward 层次聚类，模块数设为 3–6。各模块使用 clusterProfiler[18] 进行 GO 生物过程富集，'
    '阈值为 P < 0.05 且 q < 0.1。分支依赖基因采用 BEAM[19] 在五个分期的 12 个分支点处识别，'
    '阈值为 qval < 0.01，并进行相同的 GO 富集分析。'
),
19: (
    'Slingshot[20] 分析使用 slingshot 2.6.0，以整合后的 UMAP 坐标和元数据为输入，按疾病分期分别进行。'
    '在每一分期中，以 CytoTRACE2 评分最高的 Stem cells 细胞簇为起点推断轨迹。'
    '提取拟时间后，用于评估与 Monocle2 结果的一致程度。'
),
21: (
    '使用 hdWGCNA 0.4.12[21] 在预设细胞亚群（包括 MAST 细胞）中构建共表达网络。'
    '保留在至少 5% 细胞中表达的基因；为降低表达稀疏性，构建元细胞时设 k = 25，最多 10 个共享细胞。'
    '对 signed 网络评估一系列软阈值幂次，选择使无尺度拓扑拟合度 R² ≥ 0.8 的最小幂次。'
    '识别共表达模块后，提取各模块前 10 个枢纽基因，并使用各模块前 25 个基因通过 UCell 在单细胞水平计算模块活性。'
),
22: (
    '作为稳健性检验，另采用传统 WGCNA 流程[22]复核：选取 2,500 个高变基因并强制纳入目标基因，'
    '元细胞设 k = 30，软阈值范围为 1–20，模块划分参数为 deepSplit 2、最小模块大小 20 和合并切割高度 0.20。'
    '该分析用于判断目标受体及信号相关基因是否稳定归入同一共表达模块。'
),
24: (
    '细胞通讯概率使用 CellChat 2.2.0[23] 推断，配体–受体数据库为 CellChatDB.human v2（3,233 对配体–受体）。'
    '按疾病分期或比较组分别构建 CellChat 对象，并采用统一细胞类型注释。'
    '通讯概率采用 triMean 稳健平均计算，并计入细胞类型丰度；显著性通过置换检验（默认 100 次）评估。'
    '随后在通路水平汇总通讯网络。'
),
25: (
    'NicheNet 2.2.1.1[24] 用于以 sender 细胞表达的配体解释 receiver 细胞的差异表达。'
    '先验网络包括软件包提供的配体–受体网络、配体–靶基因矩阵和加权网络；以在至少 10% 细胞中检出的基因作为背景集。'
    '基于 receiver 细胞差异表达基因计算配体活性，并结合配体表达量和先验配体–靶基因权重对候选配体排序。'
),
26: (
    '为评估随疾病分期变化的通讯，合并六个分期（Normal、SG、CAG、IM、EGC 和 AGC）的 CellChat 对象并统一细胞标签。'
    '相邻分期采用基于 weight 和 count 度量的差异相互作用分析；度量经缩放后，变化量定义为后一分期减去前一分期，并在比较模式下排序。'
    '在配体–受体对层面，某一方向的通讯强度定义为特定复合物在所有 sender–receiver 组合上的概率之和，'
    '相邻分期变化量为后一分期与前一分期强度之差。'
    '显著上调定义为变化量不低于全局最大值的 1%，且前一分期强度接近零，或变化量不低于前一分期强度的 50%；'
    '显著下调定义为下降幅度不低于全局最大值的 1%、前一分期强度不低于全局最大值的 2%，且下降幅度不低于前一分期强度的 30%。'
    '共考察五个相邻分期比较中的配体–受体变化。'
),
28: (
    '为将配体–受体信号与下游转录程序联系起来，整合 CellChat[23] 推断的差异显著配体–受体相互作用、'
    'pySCENIC[25] 推断的转录因子调控子活性和四种机器学习模型，构建分期特异的上皮细胞–肥大细胞配体–受体–转录因子–靶基因调控网络。'
    '分析涵盖 CAG、IM、EGC 和 AGC；Normal 与 SG 期因未观察到核心配体–受体轴的显著差异而未纳入。'
    '依据 CellChat 推断的细胞间相互作用强度，选择 KRT17 tumor、Stem、SPEM、LTC4S MAST 和 RPL MAST 五类细胞进行建模。'
),
29: (
    '调控子活性由 pySCENIC 推断。关键转录因子通过 RandomForest、XGBoost、GradientBoosting 和 ExtraTrees 四种模型筛选；'
    '保留在相应亚型至少 5% 细胞中检出，且其调控子活性与配体–受体轴活性呈 Spearman 相关（rho > 0.3）的转录因子。'
),
30: (
    '对每一受体亚型，配体–受体轴活性定义为相反谱系 sender 细胞指向该亚型的相应配体–受体轴的 CellChat 通讯概率之和；'
    '在单细胞层面，以该概率乘以（1 + 受体基因表达 z-score）表示。'
    '转录因子与配体–受体轴的关联通过细胞间 AUCell[25] 调控子活性与轴活性的 Spearman 相关量化。'
    '靶基因取四类基因的交集：调控子靶基因、NicheNet[24] 先验配体–靶基因前 100 位、hdWGCNA[21] 共表达模块基因，'
    '以及在相应亚型超过 20% 细胞中表达的基因。'
    '调控链以桑基图展示，节点依次为配体细胞亚型、配体、受体、受体细胞亚型、关键转录因子和靶基因。'
),
32: (
    '除另有说明外，所有统计检验均为双侧，P 值采用 Benjamini–Hochberg 方法[13]进行多重检验校正。'
    '细胞亚型组成的跨分期比较以样本（患者）而非单个细胞为推断单位，亚型丰度以样本内细胞百分比表示。'
    '置换检验在随机种子 42 下置换标签 999 次，Fisher 精确检验采用 Monte Carlo 模拟（B = 2,000）。'
    '差异表达基因和标志基因采用 Wilcoxon 秩和检验[14]评估；细胞通讯显著性通过置换检验（默认 100 次）评估。'
    '统计分析在 R 4.2.2 和 Python 中完成。'
),
}


def is_sup(run):
    return any(v.get(ns + 'val') == 'superscript' for v in run.iter(ns + 'vertAlign'))


def run_text(run):
    return ''.join(t.text or '' for t in run.iter(ns + 't'))


def make_run(text, template):
    r = ET.Element(ns + 'r')
    rpr = template.find(ns + 'rPr')
    if rpr is not None:
        r.append(copy.deepcopy(rpr))
    t = ET.SubElement(r, ns + 't')
    if text[:1].isspace() or text[-1:].isspace():
        t.set('{' + XML + '}space', 'preserve')
    t.text = text
    return r


def set_paragraph_text(p, new_text):
    runs = p.findall(ns + 'r')
    normal_runs = [r for r in runs if not is_sup(r)]
    sup_runs = [r for r in runs if is_sup(r)]
    if not normal_runs:
        raise RuntimeError('No normal run template')
    normal_tpl = normal_runs[0]
    sup_tpl = sup_runs[0] if sup_runs else None

    old_cites = CITE_RE.findall(''.join(run_text(r) for r in runs))
    new_cites = CITE_RE.findall(new_text)
    if sorted(old_cites) != sorted(new_cites):
        raise RuntimeError(f'Citation mismatch: {old_cites} -> {new_cites}')

    for r in runs:
        p.remove(r)
    ppr = p.find(ns + 'pPr')
    insert_idx = list(p).index(ppr) + 1 if ppr is not None else 0

    for part in CITE_RE.split(new_text):
        if not part:
            continue
        template = sup_tpl if CITE_RE.fullmatch(part) else normal_tpl
        if template is None:
            raise RuntimeError('Citation appears but no superscript template')
        p.insert(insert_idx, make_run(part, template))
        insert_idx += 1


xml_bytes = zipfile.ZipFile(SRC).read('word/document.xml')
xml_text = xml_bytes.decode('utf-8')
head = xml_text[:xml_text.find('>') + 1]
for prefix, uri in re.findall(r'xmlns:([A-Za-z0-9_.-]+)="([^"]+)"', head):
    ET.register_namespace(prefix, uri)
m = re.search(r'xmlns="([^"]+)"', head)
if m:
    ET.register_namespace('', m.group(1))

root = ET.fromstring(xml_bytes)
paras = list(root.iter(ns + 'p'))
if len(paras) < max(REVISED):
    raise RuntimeError('Document paragraph count unexpected')

for pno, text in REVISED.items():
    set_paragraph_text(paras[pno - 1], text)

new_xml = b'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n' + ET.tostring(root, encoding='utf-8')

with zipfile.ZipFile(SRC, 'r') as zin, zipfile.ZipFile(OUT, 'w') as zout:
    for item in zin.infolist():
        data = new_xml if item.filename == 'word/document.xml' else zin.read(item.filename)
        zout.writestr(item, data)

shutil.copy2(OUT, WORK_COPY)
print(f'WROTE: {OUT}')
print(f'WROTE: {WORK_COPY}')
