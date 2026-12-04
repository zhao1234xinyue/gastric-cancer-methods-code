import copy
import re
import shutil
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

SRC = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订.docx')
OUT = Path(r'C:\Users\赵玉森\Desktop\胃癌多组学_Methods_中文版_Nature级修订_v2.docx')
WORK = Path(r'C:\Users\赵玉森\WorkBuddy\2026-11-25-09-12-19\胃癌多组学_Methods_中文版_Nature级修订_v2.docx')

W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
XML = 'http://www.w3.org/XML/1998/namespace'
ns = '{' + W + '}'
CITE_RE = re.compile(r'(\[\d+\])')
TARGET = 17

NEW = (
    '轨迹相关基因通过 differentialGeneTest 在拟时间的自然样条模型下识别，阈值为 qval < 0.01。'
    '为汇总连续拟时间上的表达变化，按拟时间排序后将细胞划分为 20 个区间，计算各区间平均表达量并进行逐基因 z-score 转换；'
    '趋势方向按 Spearman rho 判定，rho > 0.3 为上升，rho < −0.3 为下降，其余为瞬时。'
    '基因按相关距离进行 Ward 层次聚类，模块数设为 3–6。'
    '各模块使用 clusterProfiler[18] 进行 GO 生物过程富集，阈值为 P < 0.05 且 q < 0.1。'
    '分支依赖基因采用 BEAM[19] 在各疾病分期的轨迹分支点处识别；五个分期共鉴定到 12 个分支点，'
    '阈值为 qval < 0.01，并进行相同的 GO 富集分析。'
)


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
p = paras[TARGET - 1]
runs = p.findall(ns + 'r')
normal_tpl = next(r for r in runs if not is_sup(r))
sup_tpl = next(r for r in runs if is_sup(r))

old_cites = CITE_RE.findall(''.join(run_text(r) for r in runs))
new_cites = CITE_RE.findall(NEW)
assert sorted(old_cites) == sorted(new_cites), (old_cites, new_cites)

for r in runs:
    p.remove(r)
ppr = p.find(ns + 'pPr')
insert_idx = list(p).index(ppr) + 1 if ppr is not None else 0
for part in CITE_RE.split(NEW):
    if not part:
        continue
    tpl = sup_tpl if CITE_RE.fullmatch(part) else normal_tpl
    p.insert(insert_idx, make_run(part, tpl))
    insert_idx += 1

new_xml = b'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n' + ET.tostring(root, encoding='utf-8')
with zipfile.ZipFile(SRC, 'r') as zin, zipfile.ZipFile(OUT, 'w') as zout:
    for item in zin.infolist():
        data = new_xml if item.filename == 'word/document.xml' else zin.read(item.filename)
        zout.writestr(item, data)
shutil.copy2(OUT, WORK)
print(f'WROTE: {OUT}')
