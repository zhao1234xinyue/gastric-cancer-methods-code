import copy
import re
import shutil
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_marker对齐版.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订.docx')
WORK = Path(r'C:\Users\赵玉森\WorkBuddy\2026-11-25-09-12-19\胃癌多组学_Methods_中文版_Nature级修订.docx')

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
XML = 'http://www.w3.org/XML/1998/namespace'
ns = '{' + W + '}'
CITE_RE = re.compile(r'(\[\d+\])')

NEW = {
6: (
    '整合效果使用 scib_metrics 0.5.6[10] 的 Benchmarker 模块评价。批次校正指标包括 PCR comparison、graph connectivity、'
    'iLISI、kBET 和 BRAS；生物学信息保持指标包括 isolated labels、KMeans NMI、KMeans ARI、silhouette label 和 cLISI。'
    '按照 scIB 框架[10]，综合得分为 0.4 × 批次校正得分 + 0.6 × 生物学信息保持得分。'
    'scANVI 综合得分最高（0.5868），其后依次为 scVI（0.5547）、FastMNN（0.4939）、Harmony（0.4487）、'
    'BBKNN 与未校正基线（均为 0.4342）和 RPCA（0.3886）。因此选用 30 维 scANVI 潜在空间作为下游整合表征。'
    '基准评估中的 scANVI 采用细胞类型标签监督设置；下游聚类与注释使用独立生成的、未输入细胞类型标签的 scANVI 潜在表征，'
    '以避免先验标签影响。'
),
10: (
    '细胞组成分析以样本而非单个细胞为统计推断单位，亚型丰度定义为某亚型细胞占该样本全部细胞的比例。'
    '疾病分期按 Normal、SG、CAG、IM、EGC 和 AGC 排列，并在每一亚型内进行分期两两比较。'
    '每一分期对以置换检验作为主检验：以两组均值之差的绝对值为统计量，在随机种子 42 下置换标签 999 次，'
    '经验 P 值按（1 + 统计量不小于观测值的置换次数）/1,000 计算。'
    'Fisher 精确检验作为敏感性分析，基于检出（比例 >0）与未检出的 2 × 2 列联表，P 值由 Monte Carlo 模拟估计（B = 2,000）。'
    'Benjamini–Hochberg 校正[13]仅应用于置换检验 P 值，并在每一亚型内对所有分期对进行，以 q < 0.05 为显著。'
    '跨平台比较采用 Wilcoxon 秩和检验[14]，并同样进行 Benjamini–Hochberg 校正。'
),
32: (
    '除另有说明外，所有统计检验均为双侧，P 值采用 Benjamini–Hochberg 方法[13]进行多重检验校正。'
    '细胞亚型组成的跨分期比较以样本而非单个细胞为推断单位，亚型丰度以样本内细胞百分比表示；'
    '置换检验作为主检验，Fisher 精确检验作为敏感性分析，多重检验校正仅应用于置换检验 P 值。'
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
    normal_tpl = normal_runs[0]
    sup_tpl = sup_runs[0] if sup_runs else None
    old_cites = CITE_RE.findall(''.join(run_text(r) for r in runs))
    new_cites = CITE_RE.findall(new_text)
    if sorted(old_cites) != sorted(new_cites):
        raise RuntimeError(f'citation mismatch: {old_cites} -> {new_cites}')
    for r in runs:
        p.remove(r)
    ppr = p.find(ns + 'pPr')
    insert_idx = list(p).index(ppr) + 1 if ppr is not None else 0
    for part in CITE_RE.split(new_text):
        if not part:
            continue
        tpl = sup_tpl if CITE_RE.fullmatch(part) else normal_tpl
        if tpl is None:
            raise RuntimeError('citation without superscript template')
        p.insert(insert_idx, make_run(part, tpl))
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
for pno, text in NEW.items():
    set_paragraph_text(paras[pno - 1], text)

new_xml = b'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n' + ET.tostring(root, encoding='utf-8')
with zipfile.ZipFile(SRC, 'r') as zin, zipfile.ZipFile(OUT, 'w') as zout:
    for item in zin.infolist():
        data = new_xml if item.filename == 'word/document.xml' else zin.read(item.filename)
        zout.writestr(item, data)
shutil.copy2(OUT, WORK)
print(f'WROTE: {OUT}')
